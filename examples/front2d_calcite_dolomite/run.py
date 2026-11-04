"""2D calcite-dolomite front, ADAP, with asrtm-dg (persistent core/halo mesh, DG1 history with reaction
increments). Reads config_chem200.toml and writes an HDF5 file with one group ts_<k> per physical step
(transport mesh and fields, chemistry-grid fields, DG1 reaction history) and a JSON summary.
By default the DG1 history is kept across mesh rebuilds (F2A, history-preserving rebuild) and the fast code
path is used, as in the paper driver; --no-f2a and --no-fast select the plain paths.
Usage: python examples/front2d_calcite_dolomite/run.py [--steps N] [--output-dir DIR] [--no-f2a] [--no-fast]
       [--resume]"""
import argparse
import json
import os
import sys
import time
import tomllib
from pathlib import Path

for key, value in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       MKL_NUM_THREADS="1", FI_PROVIDER="tcp").items():
    os.environ.setdefault(key, value)
sys.dont_write_bytecode = True

import h5py  # noqa: E402
from adaptdg.loops.mesh_policy import ReactiveTransportPolicy2D  # noqa: E402
from asrtm_dg import (  # noqa: E402
    AdaptivitySettings, EquilibriumCalciteDolomite2DPhreeqcRM, RunSettings,
    mineral_moles_per_kgw_to_bulk_mol_m3_2d, run_reactive_transport)

HERE = Path(__file__).resolve().parent
COMPONENTS = ("Ca", "C", "Cl", "Mg")
REBUILD_INTERVAL, SOLVES = 8, 2


def write_step(h5, record, shape):
    g = h5.create_group(f"ts_{record.step}")
    g.attrs.update(python_step_index=record.step, physical_step=record.step + 1, time_seconds=record.time,
                   refinement_solves=record.refinement_solves, mesh_updates=record.mesh_updates,
                   final_triangles=record.triangles.shape[0])

    def put(group, name, data):
        group.create_dataset(name, data=data, compression="gzip", shuffle=True)

    chk = g.create_group("checkpoint")
    for label, source in (("chemistry_input_mol_L", record.chemistry_input_concentrations),
                          ("chemistry_output_mol_L", record.chemistry_output_concentrations)):
        sub = chk.create_group(label)
        for name in COMPONENTS:
            put(sub, name, source[name])
    hist = chk.create_group("dg1_reaction_history")
    for label, source in (("current", record.reaction_history_cell_values),
                          ("older", record.older_reaction_history_cell_values)):
        sub = hist.create_group(label)
        for name in COMPONENTS:
            put(sub, name, source[name])
    tr = g.create_group("transport")
    put(tr, "triangles", record.triangles)
    put(tr, "node_coordinates", record.transported_node_coordinates[COMPONENTS[0]])
    for label, source in (("cell_averages_mol_L", record.transported_cell_averages),
                          ("nodal_values_mol_L", record.transported_nodal_values),
                          ("error_indicators", record.cell_indicators)):
        sub = tr.create_group(label)
        for name in COMPONENTS:
            put(sub, name, source[name])
    s = record.chemistry_result
    chem = g.create_group("chemistry_grid")
    mol, conc = chem.create_group("aqueous_mol_per_kgw"), chem.create_group("aqueous_mol_L")
    for name in COMPONENTS:
        put(mol, name, s.molalities[name].reshape(shape))
        put(conc, name, record.chemistry_output_concentrations[name])
    put(chem, "CO3-2_mol_per_kgw", s.carbonate.reshape(shape))
    put(chem, "pH", s.ph.reshape(shape))
    bulk, kgw = chem.create_group("minerals_bulk_mol_per_m3"), chem.create_group("minerals_mol_per_kgw")
    for name, values in (("Calcite", s.calcite.reshape(shape)), ("Dolomite", s.dolomite.reshape(shape))):
        put(bulk, name, mineral_moles_per_kgw_to_bulk_mol_m3_2d(values))
        put(kgw, name, values)
    h5.flush()


def load_checkpoint(path):
    """Read what a resumed run needs from the HDF5 file of the previous segment: the chemistry inputs of
    every completed step (replayed), the transport triangles and both DG1 reaction histories of the last."""
    with h5py.File(path, "r") as h5:
        done = 0
        while f"ts_{done}" in h5:
            done += 1
        if done == 0:
            raise SystemExit(f"{path}: no completed step to resume from")
        replay = [{name: h5[f"ts_{k}/checkpoint/chemistry_input_mol_L/{name}"][()] for name in COMPONENTS}
                  for k in range(done)]
        last = h5[f"ts_{done - 1}"]
        triangles = last["transport/triangles"][()]
        history = {label: {name: last[f"checkpoint/dg1_reaction_history/{label}/{name}"][()]
                           for name in COMPONENTS} for label in ("current", "older")}
    return done, replay, triangles, history["current"], history["older"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", type=Path, default=HERE / "config_chem200.toml")
    ap.add_argument("--steps", type=int, default=4, help="time steps to run (of the configured total)")
    ap.add_argument("--output-dir", type=Path, default=HERE.parents[1] / "out" / "front2d_calcite_dolomite")
    ap.add_argument("--no-f2a", action="store_true", help="rebuild the DG1 history from chemistry-grid averages")
    ap.add_argument("--no-fast", action="store_true", help="plain code path (round-off differences only)")
    ap.add_argument("--resume", action="store_true", help="continue the HDF5 file of the output directory")
    ap.add_argument("--overwrite", action="store_true", help="start a new file (default)")
    a = ap.parse_args()
    if a.resume and a.overwrite:
        ap.error("--resume and --overwrite are exclusive")
    cfg = tomllib.loads(a.config.read_text())
    nx, ny = cfg["chemistry"]["cells"]
    ad, tr = cfg["adaptivity"], cfg["transport"]
    database = (a.config.resolve().parent / cfg["chemistry"]["database"]).resolve()
    engine = EquilibriumCalciteDolomite2DPhreeqcRM(
        shape=(ny, nx), database=database, threads=cfg["chemistry"].get("threads", 1))
    name = f"calcite_dolomite_2d_steps{cfg['time']['steps']}_ref{SOLVES}"
    a.output_dir.mkdir(parents=True, exist_ok=True)
    path = a.output_dir / f"{name}.h5"
    restart = {}
    start = 0
    if a.resume:
        start, replay, triangles, current, older = load_checkpoint(path)
        if start >= a.steps:
            raise SystemExit(f"{start} steps are already complete; nothing to resume (--steps {a.steps})")
        restart = dict(start_step=start, chemistry_replay_inputs=replay, restart_transport_triangles=triangles,
                       restart_reaction_history=current, restart_older_reaction_history=older)
    started = time.perf_counter()
    settings = RunSettings(
        lower=tuple(cfg["mesh"]["lower"]), upper=tuple(cfg["mesh"]["upper"]), chemistry_cells=(nx, ny),
        time_step=cfg["time"]["step"], steps=cfg["time"]["steps"], diffusion=tr["diffusion"],
        velocity=tuple(tr["velocity"]), degree=tr["degree"],
        adaptivity=AdaptivitySettings(
            ad["theta"], ad["epsilon_chem"], ad["eligibility_factor"], ad["tie_tolerance"],
            tuple(ad["initial_cells_2d"]), ad["maximum_refinements"]),
        negative_concentration_policy=tr["negative_concentration_policy"], time_scheme=cfg["time"]["scheme"],
        left_inlet_y_min=tr["left_inlet_y_min"], top_inlet_x_max=tr["top_inlet_x_max"],
        steps_to_run=a.steps, maximum_refinement_solves=SOLVES, retain_all_steps=False,
        transport_policy=ReactiveTransportPolicy2D(
            maximum_solves=SOLVES, corridor_width_in_chemistry_cells=3.0, target_size_in_chemistry_cells=2.5,
            core_corridor_width_in_chemistry_cells=1.5, core_target_size_in_chemistry_cells=1.25,
            mesh_rebuild_interval=REBUILD_INTERVAL, reused_mesh_maximum_solves=1),
        reaction_increment_history=True,
        history_policy="rebuild" if a.no_f2a else "f2a", fast=not a.no_fast, **restart,
        step_callback=lambda record: write_step(h5, record, (ny, nx)),
        progress=lambda record: print(
            f"step {record.step + 1}/{a.steps}: {record.triangles.shape[0]} triangles, "
            f"{record.refinement_solves} transport solves, {time.perf_counter() - started:.0f} s", flush=True))
    with h5py.File(path, "a" if a.resume else "w") as h5:
        result = run_reactive_transport(settings, engine)
        for key in ("chemistry_x_edges", "chemistry_y_edges"):
            if key in h5:
                del h5[key]
        h5.create_dataset("chemistry_x_edges", data=result.raw.chemistry_x_edges)
        h5.create_dataset("chemistry_y_edges", data=result.raw.chemistry_y_edges)
        completed = sum(key.startswith("ts_") for key in h5)
        final_time = float(h5[f"ts_{completed - 1}"].attrs["time_seconds"])
    (a.output_dir / f"{name}.json").write_text(json.dumps(
        {"case": cfg["case"]["name"], "completed_steps": completed, "requested_steps": cfg["time"]["steps"],
         "refinement_limit": SOLVES, "time_step_seconds": cfg["time"]["step"],
         "final_time_seconds": final_time}, indent=2))
    print(f"Completed {completed}/{cfg['time']['steps']} steps; output in {a.output_dir}")


if __name__ == "__main__":
    main()

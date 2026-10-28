"""Engesgaard benchmark with asrtm-dg: residual minimisation on a uniform mesh (100 cells), chemistry 100 cells,
dt = 533 s, 40 steps, the conservative coupling (DG1 history, reaction increment) and the charge-preserving
positivity fix. Writes the HDF5 layout (aqueous mol/m^3, minerals mol/m^3 bulk) to
out/engesgaard/Calcite-Dolomite-RM-uniform-B1.h5. Usage: python examples/engesgaard_1d/run.py"""
import os
import sys
import time
from pathlib import Path

for key, value in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       MKL_NUM_THREADS="1", FI_PROVIDER="tcp").items():
    os.environ.setdefault(key, value)
sys.dont_write_bytecode = True

import h5py  # noqa: E402
import numpy as np  # noqa: E402
from asrtm_dg import (  # noqa: E402
    AdaptivitySettings1D, EngesgaardPhreeqcRM, RunSettings1D, mineral_moles_per_kgw_to_bulk_mol_m3,
    run_reactive_transport_1d)

ROOT = Path(__file__).resolve().parents[2]
N, L, DT, STEPS, D, V, POR = 100, 0.5, 533.0, 40, 6.28125e-8, 9.380863039399625e-6, 0.32


def main():
    t0 = time.perf_counter()
    chem = EngesgaardPhreeqcRM(cells=N, database=ROOT / "data/database/phreeqc.dat")
    settings = RunSettings1D(
        lower=0.0, upper=L, chemistry_cells=N, time_step=DT, steps=STEPS, diffusion=D, velocity=V,
        adaptivity=AdaptivitySettings1D.uniform(N),
        progress=lambda k, n, info: print(f"step {k}/{n}  {time.perf_counter() - t0:.1f} s", flush=True)
        if k % 10 == 0 else None)
    result = run_reactive_transport_1d(settings, chem)
    s = result.extra["last_chemistry"]
    x = result.extra["chemistry_centres"]
    fields = {"Ca": 1000 * s.concentrations["Ca"], "C": 1000 * s.concentrations["C"],
              "Cl": 1000 * s.concentrations["Cl"], "Mg": 1000 * s.concentrations["Mg"],
              "CO3-2": 1000 * s.carbonate,
              "Calcite": mineral_moles_per_kgw_to_bulk_mol_m3(s.calcite, porosity=POR),
              "Dolomite": mineral_moles_per_kgw_to_bulk_mol_m3(s.dolomite, porosity=POR)}
    clipped = float(sum(result.raw.clip_added.values()))
    out = ROOT / "out/engesgaard/Calcite-Dolomite-RM-uniform-B1.h5"
    out.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(out, "w") as h5:
        h5.attrs.update(case="engesgaard_rm_uniform_revision",
                        model="asrtm-dg + adaptdg (residual minimisation, uniform)",
                        snapshot="last_timestep", final_time_seconds=STEPS * DT, time_steps=STEPS,
                        time_step_seconds=DT, porosity=POR, aqueous_units="mol/m^3",
                        mineral_units="mol/m^3 bulk", solids_mode="mol_m3_bulk", clipped_mass=clipped)
        h5.create_dataset("x", data=x).attrs.update(units="m", location="cell_centers")
        g = h5.create_group("fields")
        for k, v in fields.items():
            g.create_dataset(k, data=np.asarray(v, dtype=float))
    print(f"{out} | clipped mass {clipped}")


if __name__ == "__main__":
    main()

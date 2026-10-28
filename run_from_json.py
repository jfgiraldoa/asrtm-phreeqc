"""Run the 1D cation-exchange ADAP case described by problem.json and numerics.json.

Calls run_reactive_transport_1d of asrtm-dg (same sequence as examples/cation_exchange_1d/run.py); only the values
are read from the JSON files. Entries marked "documented only" in their note are not read. Usage: python run_from_json.py
"""
import json
import os
import sys
import time
from pathlib import Path

for k, v in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
                 FI_PROVIDER="tcp").items():
    os.environ.setdefault(k, v)
sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
import numpy as np  # noqa: E402
from asrtm_dg import AdaptivitySettings1D, CationExchangePhreeqcRM, RunSettings1D, run_reactive_transport_1d  # noqa: E402

def load(name):
    d = json.load(open(ROOT / name))
    return {k: {kk: vv["default"] for kk, vv in g.items()} for k, g in d.items() if isinstance(g, dict)}
P, N = load("problem.json"), load("numerics.json")
g, f, c, t = P["geometry"], P["flow_and_transport"], P["chemistry"], P["time"]
a, o = N["error_estimator_and_adaptivity"], N["parallel_and_io"]
if (g["dimension"], c["type"], N["transport_discretisation"]["method"], a["enabled"]) != (
        1, "cation_exchange", "residual_minimization", True):
    sys.exit("run_from_json.py supports only: dimension 1, chemistry cation_exchange, residual_minimization, adaptive.")
nc = int(g["chemistry_cells"])
pe = int(round(f["velocity"] * (g["domain_upper"] - g["domain_lower"]) / f["diffusion_dispersion"]))
steps = int(t["number_of_steps"])
adaptivity = AdaptivitySettings1D(theta=a["theta"], epsilon_chem=a["epsilon_chem"], eligibility_factor=a["eligibility_factor"],
                                  tie_tolerance=a["tie_tolerance"], initial_cells=a["initial_cells"],
                                  first_step_solves=a["first_step_solves"], step_solves=a["step_solves"],
                                  coarsen_tol=a["coarsen_tol"], coarsen_interval=a["coarsen_interval"],
                                  penalty=N["transport_discretisation"]["sip_penalty"], positivity=N["chemistry_coupling"]["positivity"])
out = ROOT / o["output_dir"] / o["output_file"].format(pe=pe, chemistry_cells=nc)
out.parent.mkdir(parents=True, exist_ok=True)
t0 = time.perf_counter()
chem = CationExchangePhreeqcRM(cells=nc, database=ROOT / c["database"])
settings = RunSettings1D(lower=g["domain_lower"], upper=g["domain_upper"], chemistry_cells=nc, time_step=t["time_step"],
                         steps=steps, diffusion=f["diffusion_dispersion"], velocity=f["velocity"], adaptivity=adaptivity,
                         progress=lambda k, n, info: print(f"step {k}/{n}  {time.perf_counter() - t0:.1f} s", flush=True)
                         if k % 100 == 0 or k == n else None)
result = run_reactive_transport_1d(settings, chem)
mol, cells = result.extra["last_chemistry"].molalities, result.extra["cells"]
np.savez(out, x=result.extra["chemistry_centres"], edges=result.extra["edges"],
         seconds=time.perf_counter() - t0, mean_cells=np.mean(cells),
         **{s: 1000.0 * np.asarray(mol[s]) for s in ("Cl", "K", "Ca", "Na")})
print(f"Pe {pe} chem {nc}: {np.mean(cells):.0f} cells, {time.perf_counter() - t0:.1f} s -> {out}")

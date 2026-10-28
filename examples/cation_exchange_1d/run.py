"""Cation-exchange column (1D, ADAP) with asrtm-dg. Saves final molalities (mmol/kgw) on the chemistry-cell
centres, the final transport mesh and the wall time to an .npz.
Usage: python examples/cation_exchange_1d/run.py PE CHEM_CELLS OUT.npz   (PE = 100, 1000 or 10000)"""
import os
import sys
import time
from pathlib import Path

for key, value in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       MKL_NUM_THREADS="1", FI_PROVIDER="tcp").items():
    os.environ.setdefault(key, value)
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from asrtm_dg import (  # noqa: E402
    AdaptivitySettings1D, CationExchangePhreeqcRM, RunSettings1D, run_reactive_transport_1d)

ROOT = Path(__file__).resolve().parents[2]
DIFFUSION = {100: 1e-7, 1000: 1e-8, 10000: 1e-9}


def main():
    pe, nc, out = int(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
    t0 = time.perf_counter()
    chem = CationExchangePhreeqcRM(cells=nc, database=ROOT / "data/database/phreeqc.dat")
    settings = RunSettings1D(
        lower=0.0, upper=0.08, chemistry_cells=nc, time_step=0.543216, steps=900, diffusion=DIFFUSION[pe],
        velocity=1.25e-4, adaptivity=AdaptivitySettings1D(),
        progress=lambda k, n, info: print(f"step {k}/{n}  {time.perf_counter() - t0:.1f} s", flush=True)
        if k % 100 == 0 else None)
    result = run_reactive_transport_1d(settings, chem)
    mol = result.extra["last_chemistry"].molalities
    cells = result.extra["cells"]
    np.savez(out, x=result.extra["chemistry_centres"], edges=result.extra["edges"],
             seconds=time.perf_counter() - t0, mean_cells=np.mean(cells),
             **{s: 1000.0 * np.asarray(mol[s]) for s in ("Cl", "K", "Ca", "Na")})
    print(f"Pe {pe} chem {nc}: {np.mean(cells):.0f} cells, {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()

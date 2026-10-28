"""Case 4 (porosity change, gypsum precipitation and clogging) with asrtm-dg: DG1 transport with history, local
conservative positivity, 80 chemistry cells. Writes history.sqlite3 (one row per step, row 0 = initial state) and a
JSON summary. Needs ASRTM_CASE4_DATA (folder with phreeqc_database.txt and initial_solutions.phrq of the
benchmark of Xie et al. (2015), not redistributed here).
Usage: python examples/case4_porosity/run.py --cells 80 (--steps N | --years Y) --output-dir DIR"""
import argparse
import json
import os
import sqlite3
import sys
import time
import zlib
from pathlib import Path

for key, value in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       MKL_NUM_THREADS="1", FI_PROVIDER="tcp").items():
    os.environ.setdefault(key, value)
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402

ARRAY_COLUMNS = ("porosity", "concentrations", "calcite_mol", "gypsum_mol", "nodal",
                 "boundary_net_mol_m2", "outlet_mol_l", "transport_edges")


def _blob(array):
    return zlib.compress(np.ascontiguousarray(array, dtype="<f8").tobytes(), 6)


def open_history(path, meta):
    path = Path(path)
    if path.exists():
        path.unlink()
    db = sqlite3.connect(path)
    db.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL)")
    db.execute("CREATE TABLE steps (step INTEGER PRIMARY KEY, time_s REAL NOT NULL, darcy_flux_m_s REAL NOT NULL, "
               "record TEXT NOT NULL, " + ", ".join(f"{c} BLOB" for c in ARRAY_COLUMNS) + ")")
    with db:
        for key, value in meta.items():
            db.execute("INSERT INTO meta VALUES (?, ?)", (key, json.dumps(value)))
    return db


def append_row(db, row):
    with db:
        db.execute(
            f"INSERT INTO steps (step, time_s, darcy_flux_m_s, record, {', '.join(ARRAY_COLUMNS)}) "
            f"VALUES (?, ?, ?, ?, {', '.join('?' * len(ARRAY_COLUMNS))})",
            (int(row["step"]), float(row["time_s"]), float(row["darcy_flux_m_s"]),
             json.dumps(row["record"], allow_nan=True),
             *[None if row.get(c) is None else _blob(row[c]) for c in ARRAY_COLUMNS]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=80)
    horizon = ap.add_mutually_exclusive_group(required=True)
    horizon.add_argument("--steps", type=int)
    horizon.add_argument("--years", type=float)
    ap.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parents[2] / "out" / "case4_porosity")
    a = ap.parse_args()
    # Fails with a clear message before any heavy import when the benchmark inputs are missing.
    from asrtm_dg.engines.case4 import Case4Chemistry, require_case4_data
    require_case4_data()
    from asrtm_dg import RunSettingsCase4, run_reactive_transport_case4

    a.output_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.perf_counter()
    engine = Case4Chemistry(a.cells)
    db = open_history(a.output_dir / "history.sqlite3", {
        "configuration": {"cells": a.cells, "history": "dg1", "positivity": "local", "steps": a.steps,
                          "years": a.years},
        "components": list(engine.components), "cells": a.cells, "transport_substeps": 6,
        "edges_m": np.linspace(0.0, 2.0, a.cells + 1).tolist(), "inlet_mol_l": engine.inlet.tolist(),
        "row0": "initial state before any step"})
    settings = RunSettingsCase4(
        cells=a.cells, history="dg1", positivity="local", steps=a.steps, years=a.years,
        step_callback=lambda row: append_row(db, row),
        progress=lambda k, n, row: print(
            f"step {k}/{n if n else '?'} | t = {row['time_s'] / (365.25 * 86400.0):.3f} years | "
            f"porosity min {row['porosity'].min():.5f} | {time.perf_counter() - t0:.1f} s", flush=True))
    result = run_reactive_transport_case4(settings, engine)
    db.close()
    summary = {**result.raw["summary"], "cells": a.cells, "history": "dg1", "positivity": "local"}
    (a.output_dir / f"summary_steps_000001_{summary['completed_steps']:06d}.json").write_text(
        json.dumps(summary, indent=2, default=float) + "\n")
    print(f"done: step {summary['completed_steps']}/{summary['total_steps']} in {summary['loop_seconds']:.1f} s")


if __name__ == "__main__":
    main()

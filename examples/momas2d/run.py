"""MoMaS Easy 2D, ADAP, with asrtm-dg (chemistry grid 21kc x 10kc squares, h_c = 0.1/kc).
Writes the saved fields (npz, keys geom_* and t<time>_*) and a JSON with the settings and run statistics.
Usage: python examples/momas2d/run.py --kc 2 --end-time 0.1 --save-times 0.1 --solves 3 --out out/momas2d/short.npz"""
import argparse
import json
import os
import sys
from pathlib import Path

for key, value in dict(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       MKL_NUM_THREADS="1", FI_PROVIDER="tcp").items():
    os.environ.setdefault(key, value)
sys.dont_write_bytecode = True

import numpy as np  # noqa: E402
from asrtm_dg import AdaptivitySettingsMomas, RunSettingsMomas, run_reactive_transport_momas  # noqa: E402

SPEC = Path(__file__).resolve().parent / "spec.json"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kc", type=int, default=4, help="chemistry grid: 21kc x 10kc squares, h_c = 0.1/kc")
    ap.add_argument("--regime", choices=("advective", "dispersive"), default="dispersive")
    ap.add_argument("--dt", type=float, default=0.0125)
    ap.add_argument("--end-time", type=float, default=10.0)
    ap.add_argument("--save-times", type=float, nargs="*", default=[])
    ap.add_argument("--solves", type=int, default=3)
    ap.add_argument("--theta", type=float, default=0.5)
    ap.add_argument("--eligibility", type=float, default=0.24)
    ap.add_argument("--vms", action="store_true", help="extension: transport u_bar + u_tilde (= u_dG) instead of u_bar")
    ap.add_argument("--history", choices=("persistent", "remap"), default="persistent",
                    help="persistent: DG1 history on a nested persistent mesh + reaction increments; "
                         "remap: history = chemistry means remapped every step")
    ap.add_argument("--rebuild-every", type=int, default=8)
    ap.add_argument("--kb", type=int, default=None, help="transport base mesh factor (default kc; 1 = coarsest aligned)")
    ap.add_argument("--sing-radius", type=float, default=0.0, help="cap refinement within this radius of singular points")
    ap.add_argument("--sing-min-size", type=float, default=0.0, help="minimum longest edge allowed there")
    ap.add_argument("--checkpoint-every", type=int, default=0)
    ap.add_argument("--remap", choices=("mean", "linear"), default="linear", help="transport -> chemistry transfer")
    ap.add_argument("--marking", choices=("union", "reactive"), default="union",
                    help="Dorfler on the union of species, or on one reactivity-weighted indicator")
    ap.add_argument("--no-norm-phi", action="store_true", help="unweighted L2 part of the test norm")
    ap.add_argument("--cap-before", action="store_true",
                    help="remove capped (singular) cells from the Dorfler budget instead of unmarking them after")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    settings = RunSettingsMomas(
        kc=a.kc, regime=a.regime, dt=a.dt, end_time=a.end_time, save_times=a.save_times,
        label=f"ADAP kc = {a.kc} {a.regime} {a.history}{' (VMS)' if a.vms else ''}",
        adaptivity=AdaptivitySettingsMomas(
            solves=a.solves, theta=a.theta, eligibility_factor=a.eligibility, vms=a.vms, history=a.history,
            rebuild_every=a.rebuild_every, kb=a.kb, remap=a.remap, marking=a.marking,
            norm_phi=not a.no_norm_phi, cap_before=a.cap_before, sing_radius=a.sing_radius,
            sing_min_size=a.sing_min_size),
        checkpoint_dir=(out.parent / (out.stem + "_ckpt")) if a.checkpoint_every else None,
        checkpoint_every=a.checkpoint_every)
    r = run_reactive_transport_momas(settings, SPEC).raw
    out.parent.mkdir(parents=True, exist_ok=True)
    arrays = {f"geom_{k}": v for k, v in r["geometry"].items()}
    for t, fields in r["saved"].items():
        arrays.update({f"t{t:g}_{k}": v for k, v in fields.items()})
    np.savez_compressed(out, **arrays)
    s = r["stats"]
    out.with_suffix(".json").write_text(json.dumps({**vars(a), **s}, indent=1, default=str))
    print(f"[progress] done: {s['steps']} steps, {s['seconds']:.1f} s, mean final triangles "
          f"{s['triangles_final_mean']:.0f}, sites {s['max_site_defect']:.1e}", flush=True)


if __name__ == "__main__":
    main()

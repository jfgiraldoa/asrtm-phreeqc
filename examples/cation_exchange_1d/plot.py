"""Plot the final cation-exchange profiles written by run.sh: saves out/cation_exchange_1d/profiles.png.

Usage: python plot.py [PE] [CHEM_CELLS]   (defaults 100 100, as in run.sh)
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

pe, nc = (sys.argv[1:3] + ["100", "100"][len(sys.argv[1:3]):])[:2]
out = Path(__file__).resolve().parents[2] / "out" / "cation_exchange_1d"
d = np.load(out / f"adap_Pe{pe}_c{nc}.npz")
fig, ax = plt.subplots(figsize=(5, 3.5))
for name in ("Cl", "K", "Ca", "Na"):
    ax.plot(d["x"], d[name], label=name)
ax.set_xlabel("x (m)")
ax.set_ylabel("molality (mol/kgw)")
ax.legend()
fig.tight_layout()
fig.savefig(out / "profiles.png", dpi=120)
print("saved", out / "profiles.png")

"""Plot the final Engesgaard profiles written by run.sh: saves out/engesgaard/profiles.png."""
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

out = Path(__file__).resolve().parents[2] / "out" / "engesgaard"
with h5py.File(out / "Calcite-Dolomite-RM-uniform-B1.h5") as f:
    x = f["x"][:]
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.5))
    for name in ("Ca", "Mg", "Cl"):
        axes[0].plot(x, f["fields"][name][:], label=name)
    for name in ("Calcite", "Dolomite"):
        axes[1].plot(x, f["fields"][name][:], label=name)
for ax, ylabel in zip(axes, ("concentration (mol/m^3)", "mineral (mol/m^3)")):
    ax.set_xlabel("x (m)")
    ax.set_ylabel(ylabel)
    ax.legend()
fig.tight_layout()
fig.savefig(out / "profiles.png", dpi=120)
print("saved", out / "profiles.png")

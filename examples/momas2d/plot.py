"""Plot the first mobile (transported) component of the final field written by run.sh: out/momas2d/short.png."""
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402

out = Path(__file__).resolve().parents[2] / "out" / "momas2d"
d = np.load(out / "short.npz", allow_pickle=True)
prefix = sorted(k for k in d.files if k.endswith("_triangles"))[-1][: -len("triangles")]
tri = d[prefix + "triangles"]                      # (n, 3, 2): vertices of each adaptive triangle
field = d[prefix + "tri_transported"][0]           # first mobile component, one value per triangle
n = tri.shape[0]
triang = mtri.Triangulation(tri[:, :, 0].ravel(), tri[:, :, 1].ravel(), np.arange(3 * n).reshape(n, 3))
fig, ax = plt.subplots(figsize=(7, 3.5))
cmap = ax.tripcolor(triang, facecolors=field)
fig.colorbar(cmap, label="first mobile component")
ax.set_aspect("equal")
ax.set_xlabel("x")
ax.set_ylabel("y")
fig.tight_layout()
fig.savefig(out / "short.png", dpi=120)
print("saved", out / "short.png")

# MoMaS Easy 2D (ADAP)

MoMaS reactive-transport benchmark (Easy test case), 2D geometry, dispersive and advective regimes,
adaptive RM transport on a fixed chemistry grid of 21 kc x 10 kc squares.

- Input deck: `spec.json` (benchmark parameters, read by `src/asrtm_dg/engines/momas_model.py`; the artificial
  PHREEQC database is generated from it). Runner: `run.py`, which calls `run_reactive_transport_momas` of `asrtm_dg`.
- Short run: `bash examples/momas2d/run.sh` (kc = 2, t = 0.1, a few seconds).
- Plot: `python plot.py` (from `examples/momas2d`, after `run.sh`) saves `out/momas2d/short.png`, a colour map of the first mobile component at the final time.
- Paper-scale runs: the arguments of the dispersive (V6) and advective (AV3) runs are listed in `run.sh`;
  they took hours to days on a workstation (AV3: about 59 h). Pass them as arguments: `bash run.sh <args>`.
- Output: `out/momas2d/*.npz` plus a JSON with the settings.
- Not included: the published reference maps used for the visual comparison, the result files and the figure scripts.
  The uniform DG1 version is available through `adaptivity=None` in `RunSettingsMomas` (see `docs/USAGE.md`).

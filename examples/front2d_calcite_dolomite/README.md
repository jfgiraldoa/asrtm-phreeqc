# 2D calcite-dolomite front (ADAP)

2D reactive front on a 0.5 m x 0.5 m domain, inflow at the left and top boundaries, 1920 steps of
16.826875 s, bdf2 time scheme, DG1 transport, PHREEQC chemistry on a 200 x 200 grid, persistent
core/halo adaptive mesh.

- Input deck: `config_chem200.toml` (database path relative to this folder). Runner: `run.py`, which builds the
  settings from the config and calls `run_reactive_transport` of `asrtm_dg` (transport backend `adaptdg`).
- Short run: `bash examples/front2d_calcite_dolomite/run.sh` (4 steps, about 10 s; `STEPS=n` sets n steps).
- Full run: `STEPS=1920 bash examples/front2d_calcite_dolomite/run.sh` (hours; the runner has no checkpoint or
  resume). The paper results use a 500 x 500 chemistry grid and the moving-wall condition, which this runner does
  not include; change `cells` in the config for other grids.
- Output: HDF5 file (one group `ts_<k>` per step with the transport mesh and fields, the chemistry-grid fields and the
  DG1 reaction history) and a JSON summary in `out/front2d_calcite_dolomite/`.
- Not included: the reference (uniform DG) and SUPG runs, the HDF5 results and the plotting scripts.

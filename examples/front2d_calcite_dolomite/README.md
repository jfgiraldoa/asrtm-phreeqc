# 2D calcite-dolomite front (ADAP)

2D reactive front on a 0.5 m x 0.5 m domain, inflow at the left and top boundaries, 1920 steps of
16.826875 s, bdf2 time scheme, DG1 transport, PHREEQC chemistry on a 200 x 200 grid, persistent
core/halo adaptive mesh rebuilt every 8 steps.

- Input deck: `config_chem200.toml` (database path relative to this folder). Runner: `run.py`, which builds the
  settings from the config and calls `run_reactive_transport` of `asrtm_dg` (transport backend `adaptdg`).
- Method options (defaults as in the paper driver of ASRTM-PHREEQC): the DG1 transport history is kept across
  mesh rebuilds and in-step refinements (history-preserving rebuild, F2A: exact L2 projection of the DG1
  histories onto the rebuilt mesh, exact restriction to refined children, last mesh rebuilt on a restart at a
  rebuild step) and the fast code path (solver and LU reuse, vectorised bookkeeping and transfer plans,
  multi-RHS back-solve) is used. `--no-f2a` rebuilds the history from chemistry-grid averages instead;
  `--no-fast` uses the plain code path.
- Short run: `bash examples/front2d_calcite_dolomite/run.sh` (4 steps, about 10 s; `STEPS=n` sets n steps).
  `EXTRA="--no-f2a"` or `EXTRA="--no-fast"` pass the switches above.
- Full run: `STEPS=1920 bash examples/front2d_calcite_dolomite/run.sh` (hours). `RESUME=--resume` continues the
  HDF5 file of an interrupted run (`--steps` is the total number of steps to reach). The paper results use a
  500 x 500 chemistry grid and the moving-wall condition, which this runner does not include; change `cells`
  in the config for other grids.
- Output: HDF5 file (one group `ts_<k>` per step with the transport mesh and fields, the chemistry-grid fields and the
  DG1 reaction history) and a JSON summary in `out/front2d_calcite_dolomite/`.
- Agreement with the ASRTM-PHREEQC script `examples/front2d_calcite_dolomite/run.sh` (same options, chemistry grid
  200, 160 steps, same machine and library versions): all 7042 HDF5 datasets are bitwise equal and the triangulation
  is identical at every step (3076 triangles at step 1, 8892 at step 160), for F2A with and without `--fast` and for
  `--no-f2a` with and without `--fast`. The fast and the plain paths differ from each other by round-off only
  (identical meshes; after 160 steps up to 4e-11 relative in concentrations and 3e-9 in the mineral amounts).
  A resumed run (`--resume`) is bitwise equal to the script resumed in the same way and differs from an
  uninterrupted run by round-off (about 1e-11 relative in concentrations, 3e-10 in minerals after 8 further steps).
- Not included: the reference (uniform DG) and SUPG runs, the moving-wall condition, the HDF5 results and the
  plotting scripts.

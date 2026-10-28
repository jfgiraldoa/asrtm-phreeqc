# Case 4: porosity change (Xie et al. B2)

1D gypsum-calcite system with porosity feedback (Kozeny-Carman permeability update), 80 chemistry
cells, DG1 transport with history and local conservative positivity.

- Input deck: the Case 4 example requires the PHREEQC database (`phreeqc_database.txt`) and initial solutions
  (`initial_solutions.phrq`) of the benchmark of Xie et al. (2015), which are not redistributed here; set
  `ASRTM_CASE4_DATA` to the folder that contains them (default folder: `data/external/xie_b2_case4/`, git-ignored).
  Without them the runner stops with a message naming the missing files.
- Runner: `run.py`, which calls `run_reactive_transport_case4` of `asrtm_dg` (transport backend `adaptdg`).
  Other transport variants (adaptive, DG0, BDF2, variable dt) are options of `RunSettingsCase4`; see
  `docs/USAGE.md`.
- Short run: `bash examples/case4_porosity/run.sh` (20 steps, a few seconds; `STEPS=n`).
- Longer run: `YEARS=10 bash examples/case4_porosity/run.sh` (no resume; the 100 and 1000 year adaptive runs of the
  paper took about 9 h on a workstation). The exact option set of each paper run is not recorded in this repository.
- Output: SQLite history (`history.sqlite3`, one row per step, row 0 = initial state) and a JSON summary in
  `out/case4_porosity/`.
- Not included: the paper's result files, the checkpoint/resume machinery and the comparison/plot scripts.

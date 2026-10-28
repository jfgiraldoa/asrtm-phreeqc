# Engesgaard calcite-dolomite column (1D)

Validation case: 1D reactive column with calcite dissolution and dolomite precipitation (Engesgaard
and Kipp, 1992), solved with residual-minimisation transport on a uniform mesh (100 cells, 40 steps of
533 s), PHREEQC chemistry on 100 cells.

- Run: `bash examples/engesgaard_1d/run.sh` (seconds). This is the full case, not a reduced one.
- Plot: `python plot.py` (from `examples/engesgaard_1d`, after `run.sh`) saves `profiles.png` next to the output.
- Input: the constants at the top of `examples/engesgaard_1d/run.py` and the chemistry definition in
  `src/asrtm_dg/engines/engesgaard.py` (`EngesgaardPhreeqcRM`); database `data/database/phreeqc.dat`.
  The runner calls `run_reactive_transport_1d` of `asrtm_dg`.
- Output: `out/engesgaard/Calcite-Dolomite-RM-uniform-B1.h5` (profiles in mol/m^3).
- Not included: the reference profiles used for the comparison plot.

# Cation-exchange column (1D, ADAP)

1D advection-dispersion column with cation exchange (Cl, K, Ca, Na), adaptive mesh. The Peclet number
is set by the dispersion coefficient (Pe = 1e2, 1e3 or 1e4).

- Run: `bash examples/cation_exchange_1d/run.sh [PE] [CHEM_CELLS]`, e.g. `run.sh 100 100` (about 4 s,
  900 steps). `run.sh 10000 1000` is the high-Peclet case (about 27 s; the same case that `run_from_json.py` runs).
- Plot: `python plot.py` (from `examples/cation_exchange_1d`, after `run.sh`) saves `profiles.png` next to the output.
- Input: parameters in `examples/cation_exchange_1d/run.py` (settings of `run_reactive_transport_1d`); chemistry in
  `src/asrtm_dg/engines/exchange.py`; database `data/database/phreeqc.dat`.
- Output: `out/cation_exchange_1d/adap_Pe<PE>_c<N>.npz` (final molalities, final mesh, wall time).
- Not included: the fine reference solutions, SUPG/DG comparison runs and the figure/table scripts.

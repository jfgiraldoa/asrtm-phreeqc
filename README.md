# ASRTM-PHREEQC

Adaptive stabilised reactive transport in porous media, coupling FEniCSx (transport) and PHREEQC (geochemistry).
This repository (`asrtm-phreeqc`; Python package `asrtm-dg`, import name `asrtm_dg`) holds the ASRTM-PHREEQC geochemistry layer, the coupling and the
input decks and short run scripts for the examples of the accompanying paper; the adaptive DG transport is provided by
the separate package [`adaptdg`](https://github.com/jfgiraldoa/adaptdg), used as a pluggable backend.

## Summary

Reactive transport with sharp reaction fronts is solved with a sequential non-iterative (SNIA) splitting of
transport and geochemistry. Transport is stabilised by residual minimisation in a discontinuous Galerkin (DG) norm,
which also gives species-specific error indicators. These indicators drive a chemistry-aware refinement of the
transport mesh towards the reaction fronts. Geochemistry is solved with PHREEQC through PhreeqcRM on a fixed grid,
linked to the transport mesh by a mass-conservative transfer. The scope is single-phase, saturated flow.
`asrtm-dg` wraps PhreeqcRM and calls the transport backend through a small interface; the glue API is described in
`docs/USAGE.md` and the design rules in `docs/DESIGN.md`.

## Examples

Run from any directory; `PY=/path/to/python` selects the interpreter. Output goes to `out/`. Each example folder has
its own README with the full-length case.

- **Engesgaard** (`examples/engesgaard_1d`): 1D calcite-dolomite column with equilibrium and kinetic chemistry; `bash examples/engesgaard_1d/run.sh` (seconds).
- **Cation exchange** (`examples/cation_exchange_1d`): 1D exchange column with adaptive mesh; `bash examples/cation_exchange_1d/run.sh 100` (about 4 s).
- **2D front** (`examples/front2d_calcite_dolomite`): 2D equilibrium calcite-dolomite front; `STEPS=4 bash examples/front2d_calcite_dolomite/run.sh` (about 10 s).
- **Porosity change** (`examples/case4_porosity`): gypsum precipitation and clogging; needs two input files of the benchmark of Xie et al. (2015), not redistributed here (set `ASRTM_CASE4_DATA` to the folder that contains `phreeqc_database.txt` and `initial_solutions.phrq`); `STEPS=20 bash examples/case4_porosity/run.sh` (seconds).
- **MoMaS** (`examples/momas2d`): 2D heterogeneous flow with anisotropic dispersion; `bash examples/momas2d/run.sh` (seconds).

Plots exist for the two 1D cases (`plot.py` in the example folder) and for MoMaS.

## Install

```bash
conda env create -f environment.yml    # python 3.12, fenics-dolfinx 0.11, phreeqcrm, mpich, adaptdg, ...
conda activate asrtm-phreeqc
pip install -e .
```

If `adaptdg` is not already in the environment: `pip install "git+https://github.com/jfgiraldoa/adaptdg.git@v0.1.1"`.
On macOS set `FI_PROVIDER=tcp` and single-thread BLAS (the example scripts do it). Quick tests: `python -m pytest -q`.

## Run an example

The 1D cation-exchange column at Pe = 10^4 with adaptive mesh:

```bash
python run_from_json.py                                  # about 27 s on one core
python examples/cation_exchange_1d/plot.py 10000 1000    # saves out/cation_exchange_1d/profiles.png
```

`problem.json` holds the problem definition and `numerics.json` the numerical settings, each entry with its default
value, unit and source file. Entries whose note says "documented only" are not read by the script.

## How to cite

- Software: see `CITATION.cff` (archive DOI to be added at release via Zenodo).
- Paper: Giraldo, J. F., Poulet, T., Vialle, S., & Calo, V. M. (under review). Adaptive Stabilised Reactive
  Transport in Porous Media with Reaction Fronts.

## Previous work

- Giraldo, J. F., & Calo, V. M. (2023). *Mathematical and Computational Applications*, 28(1), 7. https://doi.org/10.3390/mca28010007
- Giraldo, J. F., & Calo, V. M. (2023). *Computer Methods in Applied Mechanics and Engineering*, 417, 116285. https://doi.org/10.1016/j.cma.2023.116285
- Giraldo, J. F., & Calo, V. M. (2025). *Advances in Computational Science and Engineering*, 4.
- Liu, C., Giraldo, J. F., Calo, V. M., Regenauer-Lieb, K., & Hu, M. (2026). *Journal of Computational Physics*, 548, 114598. https://doi.org/10.1016/j.jcp.2025.114598

## License

MIT, (c) 2025-2026 Juan Felipe Giraldo Avila; see `LICENSE`. `data/database/phreeqc.dat` is distributed with PHREEQC
by the U.S. Geological Survey (public domain).

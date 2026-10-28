# asrtm-dg: chemistry layer of ASRTM-PHREEQC

`asrtm-dg` (import name `asrtm_dg`) is the **geochemistry layer** of
ASRTM-PHREEQC as a standalone library. It wraps **PhreeqcRM** (the reaction module of
PHREEQC 3) and knows **nothing about meshes or dolfinx**: it receives arrays (concentrations,
water volumes, masks) and returns the reacted state.

> **Status: pre-alpha, interface not stable.** The package is being extracted from
> working research codes; geometry, units, state, native_output and the PhreeqcRM engines are copied from the source;
> `ReactorPool`, `mask` and `transfer` are still stubs. Engines need `phreeqcrm` and a PHREEQC
> database path supplied by the caller (not bundled).

## History

This library is the successor of the **Phreeqnics** wrapper (FEniCS + PHREEQC). It is the
chemistry layer used by ASRTM (adaptive stabilised reactive transport), and it is designed so
that other applications, such as Richards flow in variably saturated soils or fractured media,
can reuse it unchanged.

## Final goal: the ASRTM-PHREEQC engine as a package

`asrtm-dg` is becoming the ASRTM-PHREEQC engine: one call runs a full reactive-transport
simulation, and the transport code is an interchangeable **backend**. The glue
(`asrtm_dg.coupling`) defines neutral `ChemistryHooks` (snapshot, react, boundary, ...) and
`RunSettings`, and a `TransportBackend` protocol (`run(hooks, settings) -> RunResult`). The
backend owns its time loop and mesh adaptation and calls the chemistry hooks; another transport
code plugs in with `register_backend(name, factory)`. The default backend `adaptdg` (separate
package, optional) reproduces the original drivers bitwise. Three families so far: the 2D
calcite-dolomite case, the two 1D cases (Engesgaard and cation exchange) and MoMaS Easy 2D.

## Dependency rule

Applications depend on this library. `adaptdg` (adaptive transport) is an **optional**
dependency of `asrtm-dg`, imported lazily and only inside `backends/adaptdg_backend.py`;
`adaptdg` never imports `asrtm-dg`. `import asrtm_dg` needs neither adaptdg, dolfinx nor
phreeqcrm.

## Install

PhreeqcRM is not pip-installable. Create a conda-forge environment first, then install the
package:

```bash
conda create -n asrtm-phreeqc -c conda-forge python=3.12 phreeqcrm
conda activate asrtm-phreeqc
pip install asrtm-dg
```

`import asrtm_dg` works without PhreeqcRM; it is imported lazily. Until the first PyPI
release, install from the repository:

```bash
pip install "git+https://github.com/jfgiraldoa/asrtm-dg.git"
```

## Usage: one call, default backend adaptdg

Needs `adaptdg` (until it is published: `pip install "git+https://github.com/jfgiraldoa/adaptdg.git"`),
dolfinx and phreeqcrm (conda-forge).

```python
from asrtm_dg import AdaptivitySettings, EquilibriumCalciteDolomite2DPhreeqcRM, RunSettings, run_reactive_transport

engine = EquilibriumCalciteDolomite2DPhreeqcRM(shape=(24, 24), database="phreeqc.dat")
adap = AdaptivitySettings(0.3, 0.5, 0.24, 0.35, (5, 5), 2)
settings = RunSettings(lower=(0, 0), upper=(0.5, 0.5), chemistry_cells=(24, 24), time_step=1500.0, steps=12, diffusion=7.07107e-10, velocity=(1e-5, -1e-5), degree=1, adaptivity=adap, time_scheme="bdf2")
result = run_reactive_transport(settings, engine, backend="adaptdg")  # result.raw = adaptdg AdaptiveRun2D
```

### 1D family (Engesgaard, cation exchange)

Needs only `adaptdg` (numpy/scipy, no dolfinx) and phreeqcrm. Separate entry point
`run_reactive_transport_1d` (the 2D API is unchanged):

```python
from asrtm_dg import (AdaptivitySettings1D, CationExchangePhreeqcRM, EngesgaardPhreeqcRM,
                      RunSettings1D, run_reactive_transport_1d)

# Cation exchange, adaptive (Pe = 100, 100 chemistry cells)
engine = CationExchangePhreeqcRM(cells=100, database="phreeqc.dat")
settings = RunSettings1D(lower=0.0, upper=0.08, chemistry_cells=100, time_step=0.543216, steps=900,
                         diffusion=1e-7, velocity=1.25e-4, adaptivity=AdaptivitySettings1D())
result = run_reactive_transport_1d(settings, engine)   # result.extra["last_chemistry"].molalities

# Engesgaard, uniform residual-minimisation mesh (adaptivity off)
engine = EngesgaardPhreeqcRM(cells=100, database="phreeqc.dat")
settings = RunSettings1D(lower=0.0, upper=0.5, chemistry_cells=100, time_step=533.0, steps=40,
                         diffusion=6.28125e-8, velocity=9.380863039399625e-6,
                         adaptivity=AdaptivitySettings1D.uniform(100))
result = run_reactive_transport_1d(settings, engine)
```

### MoMaS Easy 2D (adaptive ADAP and uniform DG1)

Needs `adaptdg` (with `loop_momas`), dolfinx and phreeqcrm. Separate entry point `run_reactive_transport_momas`; the model
is `examples/momas2d/spec.json` of ASRTM-PHREEQC (the PHREEQC database is generated from it):

```python
from asrtm_dg import AdaptivitySettingsMomas, RunSettingsMomas, run_reactive_transport_momas

# Short run of the example: chemistry grid 42 x 20 squares, t = 0.1 (adaptive); adaptivity=None runs the uniform DG1 version
settings = RunSettingsMomas(kc=2, regime="dispersive", dt=0.0125, end_time=0.1, save_times=(0.1,),
                            adaptivity=AdaptivitySettingsMomas(solves=3))
result = run_reactive_transport_momas(settings, "spec.json")   # result.raw = {"geometry", "saved", "stats"}
```

### Case 4: porosity change (Xie B2)

Needs `adaptdg` (with `adaptdg.case4`), dolfinx (except DG0/`fv0`), phreeqcrm and the benchmark inputs of Xie et al. (2015)
(not distributed here): set `ASRTM_CASE4_DATA` to the folder with `phreeqc_database.txt` and `initial_solutions.phrq`
before importing the engine. Separate entry point `run_reactive_transport_case4`; the loop is a thin step loop that
reproduces only the numerical loop of `run_case4_dg.py` (no SQLite, checkpoint/resume or CLI; rows are returned in memory):

```python
from asrtm_dg import RunSettingsCase4, run_reactive_transport_case4

# The example: DG1, 80 cells, 20 steps of 6 h. history="fv0": DG0; transport="adap_fast", positivity="local_minmod",
# adap_max_level=3: adaptive ADAP; transport="uniform_fine": uniform fine-mesh reference.
settings = RunSettingsCase4(cells=80, steps=20, progress=lambda k, n, row: print(f"step {k}/{n}"))
result = run_reactive_transport_case4(settings)   # engine=None: a new Case4Chemistry(80); pass a fresh engine per run
rows = result.raw["rows"]                         # row 0 = initial state; porosity, concentrations, minerals, records
```

## Planned API (sketch)

```python
from asrtm_dg import ReactorPool, activity_mask

pool = ReactorPool(n_cells, mode="COPY", database="phreeqc.dat", input_file="problem.pqi")
mask = activity_mask(conc, conc_ref, water_volume)
result = pool.react(conc, water_volume, dt, mask=mask)   # water_volume = theta * V
conc_new = result.state.concentrations
calcite = result.state.solids["calcite"]
```

## Folder structure

```
asrtm-dg/
├── src/asrtm_dg/   # engine, state, units, transfer, mask
├── tests/               # unit and API-surface tests
├── docs/DESIGN.md       # interface rules and extraction plan
└── .github/             # CI and release workflows
```

## Tests

```bash
pip install -e ".[dev]"
python -m pytest -q
```

## How to cite

If you use this software, please cite it (see `CITATION.cff`; a DOI will be added with the
first release) together with the references below.

## References

1. Parkhurst, D. L., & Appelo, C. A. J. (2013). Description of input and examples for PHREEQC
   version 3. *USGS Techniques and Methods*, 6-A43.

2. Parkhurst, D. L., & Wissmeier, L. (2015). PhreeqcRM: A reaction module for transport
   simulators based on the geochemical model PHREEQC. *Advances in Water Resources*, 83,
   176-189.

3. Giraldo, J. F., & Calo, V. M. (2023). An Adaptive in Space, Stabilized Finite Element
   Method via Residual Minimization for Linear and Nonlinear Unsteady
   Advection–Diffusion–Reaction Equations. *Mathematical and Computational Applications*,
   28(1), 7. [https://doi.org/10.3390/mca28010007](https://doi.org/10.3390/mca28010007)

4. Giraldo, J. F., & Calo, V. M. (2023). A variational multiscale method derived from an
   adaptive stabilized conforming finite element method via residual minimization on dual
   norms. *Computer Methods in Applied Mechanics and Engineering*, 417, 116285.
   [https://doi.org/10.1016/j.cma.2023.116285](https://doi.org/10.1016/j.cma.2023.116285)

5. Giraldo, J. F., Poulet, T., Vialle, S., & Calo, V. M. (under review). Adaptive Stabilised
   Reactive Transport in Porous Media with Reaction Fronts.

## License

This project is distributed under the MIT License, a permissive open-source license that
allows reuse, modification and distribution with proper attribution.
© 2025–2026 Juan Felipe Giraldo Avila. See the `LICENSE` file for details.

## Contributing

Contributions are welcome. Feel free to open issues, submit pull requests or suggest new
features.

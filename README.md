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

## Dependency rule

Applications (ASRTM reactive transport, fractures, Richards, …) depend on this library and on
`adaptdg` (the separate adaptive-transport package). This library must **not** import
`adaptdg` or any application package.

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

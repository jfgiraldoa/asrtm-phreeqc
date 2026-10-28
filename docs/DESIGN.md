# asrtm-phreeqc-lib design notes

## Dependency rule
Applications depend on this library (apps -> asrtm_phreeqc), never the reverse.
It must not import adaptdg, dolfinx or any app. PhreeqcRM is imported lazily so
the package imports without it.

## Key interface rule: water volume, not porosity
Chemistry receives the WATER VOLUME per cell (`theta * V`, m3 of water), never
porosity. Variable saturation (Richards) and fractured (mixed-dimension) cases
then fit the same interface: theta is whatever the flow model says. Dry cells
(water volume ~ 0) are handled by the activity mask, not by special cases in
the engine. Extensive quantities (moles) are preferred at the interface;
concentrations (mol/kgw) are converted with an explicit water volume.

## Modules
- `engine.ReactorPool`: PhreeqcRM wrapper, COPY/MIX modes,
  `react(conc, water_volume, dt, mask=None) -> ReactionResult`.
- `state`: `ChemistrySnapshot` (concentrations per component, solids such as
  calcite/dolomite, pH, SI) and `ReactionResult` (state + reaction increment).
- `units`: mol/kgw <-> mol per m3 of water.
- `transfer`: conservative cell averaging between transport and chemistry
  cells from arrays only (cell volumes, mapping); no dolfinx.
- `mask`: which cells need chemistry.

## Extraction plan from `phreeqnics` (TODO, no code copied yet)
- [ ] `chemistry.py` -> `engine.py` (PhreeqcRM setup, COPY/MIX, react loop).
- [ ] `exchange_chemistry.py` -> engine/state (exchange-based problems).
- [ ] `equilibrium_chemistry_2d.py` -> engine/state (calcite/dolomite equilibrium).
- [ ] `transfer.py` -> `transfer.py` (strip dolfinx; arrays + mapping only).
- [ ] `transfer_2d.py` -> `transfer.py` (same, 2D mapping).
- [ ] Replace porosity arguments by water volume throughout.
- [ ] Add `units` tests, then regression tests against the legacy results.

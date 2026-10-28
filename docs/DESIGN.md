# asrtm-dg design notes

## Dependency rule
Applications depend on this library (apps -> asrtm_dg), never the reverse.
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
- `state`: snapshot dataclasses copied from the source (`ChemistrySnapshot`,
  `ExchangeChemistrySnapshot`, `EquilibriumChemistry2DSnapshot`, `EasySnapshot`)
  plus the skeleton `ReactionResult` (state + reaction increment).
- `geometry`: `ReactorVolumeBasis` (fixed bulk volume, porosity, saturation;
  water volume in litres), `evolve_porosity`, `PorosityUpdate`.
- `units`: the two source mineral-basis conversions (`mineral_moles_per_kgw_to_bulk_mol_m3`,
  `..._2d`). The skeleton's guessed `mol_kgw_to_mol_m3`/`mol_m3_to_mol_kgw` were
  removed (not expressible as exact wrappers of the copied code).
- `transfer`: conservative cell averaging between transport and chemistry
  cells from arrays only (cell volumes, mapping); no dolfinx.
- `mask`: which cells need chemistry.

## Extraction plan from `phreeqnics`
Piece 3 (units + state + geometry) copied verbatim from asrtm-phreeqc-public @ a152b91;
numerics and field names unchanged, no unit harmonisation (canonical convention
undecided: mol/L water vs mol/kgw vs bulk mol/m3 coexist as in the source).

### Case-specific, to be generalised later
- `ChemistrySnapshot`: `calcite`, `dolomite`, `carbonate`, `saturation_index_calcite`, `saturation_index_dolomite` (Engesgaard).
- `EquilibriumChemistry2DSnapshot`: same calcite/dolomite fields (2D showcase).
- `ExchangeChemistrySnapshot`: generic dicts, but source components are Ca/Cl/Na/K/N.
- `EasySnapshot`: MoMaS Easy layout (`surface`, `sites`, `spectator_mol_per_l`).
- `geometry.MINERAL_MOLAR_VOLUMES_M3_MOL`: Calcite/Dolomite keys.
- `units.POROSITY_2D = 0.3` hard-coded in `mineral_moles_per_kgw_to_bulk_mol_m3_2d`.

Checklist:
- [ ] `chemistry.py` -> `engine.py` (PhreeqcRM setup, COPY/MIX, react loop).
- [ ] `exchange_chemistry.py` -> engine/state (exchange-based problems).
- [ ] `equilibrium_chemistry_2d.py` -> engine/state (calcite/dolomite equilibrium).
- [ ] `transfer.py` -> `transfer.py` (strip dolfinx; arrays + mapping only).
- [ ] `transfer_2d.py` -> `transfer.py` (same, 2D mapping).
- [ ] Replace porosity arguments by water volume throughout.
- [x] Piece 3: chemistry units, reactor volume basis, snapshot state (a152b91).
- [ ] Add `units` tests, then regression tests against the legacy results.

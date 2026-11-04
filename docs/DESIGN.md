# asrtm-dg design notes

## Dependency rule
Applications depend on this library (apps -> asrtm_dg), never the reverse.
asrtm-dg may import `adaptdg` ONLY lazily, inside functions of
`backends/adaptdg_backend.py` (optional dependency); `adaptdg` never imports asrtm-dg.
asrtm-dg must not import dolfinx or any app. PhreeqcRM is imported lazily so
the package imports without it, and `import asrtm_dg` needs neither adaptdg, dolfinx nor phreeqcrm.

## Coupling glue and transport backends
Goal: asrtm-dg is the ASRTM-PHREEQC engine; one call (`run_reactive_transport(settings, engine,
backend="adaptdg")`) runs a full simulation and the transport code is interchangeable.
- `coupling.ChemistryHooks`: neutral callbacks (`components`, `snapshot()`, `react(inputs,
  time_step)`, `boundary`, optional `seed_fields`, `solid_inventory`, `model_floor`).
  `chemistry_hooks_from_engine` builds them from an asrtm-dg engine exactly as the original
  driver touches the engine (no unit conversion at `react`: mol/L water in and out).
- `coupling.RunSettings` / `AdaptivitySettings`: neutral mirror of adaptdg's `LoopSettings2D`
  plus the run options (steps to run, restart, snapshots, persistent-mesh policy, DG1 history).
- `coupling.TransportBackend`: Protocol with one method, `run(hooks, settings) -> RunResult`.
  The backend OWNS its time loop and mesh adaptation and calls the hooks. `RunResult.raw` is the
  backend result passed through; `n_steps`, `final_time` are the common summary.
- Registry: `register_backend(name, factory)` / `get_backend(name)`. `backends.adaptdg_backend`
  registers "adaptdg" on import without importing adaptdg; a missing adaptdg raises an
  ImportError naming the optional extra.
- Why the backend owns the loop: the chemistry-aware marking needs the chemistry cell size, and
  the transport-to-chemistry transfer happens inside each step, so a plain "transport, then
  react" split would change the numerics. Equality with the original driver (bitwise,
  `np.array_equal`) is the acceptance test of the default backend.
- 1D family (`coupling_1d`): separate entry point `run_reactive_transport_1d(settings, engine,
  backend="adaptdg")` (not an overload of `run_reactive_transport`: different settings type, hooks and
  result, and a backend may support one family only). `RunSettings1D` / `AdaptivitySettings1D` mirror
  `Adap1DRun` / `Adap1DSettings`; `ChemistryHooks1D` has `components`, `snapshot()`, `react(inputs, time_step)`,
  `boundary`. `chemistry_hooks_1d_from_engine` reproduces the source drivers: `engine.snapshot`,
  `engine.react(inputs, time_step=...)` in mol/L water (no conversion), `engine.boundary[c]`, components
  `TRANSPORTED_COMPONENTS` (Engesgaard) or `EXCHANGE_COMPONENTS` (exchange). The Engesgaard uniform case is
  `AdaptivitySettings1D.uniform(N)` (= `initial_cells=N, first_step_solves=1, step_solves=1, coarsen_tol=-1,
  positivity="mixing"`). Backends implement `run_1d(hooks, settings)` (`TransportBackend1D`); the adaptdg one
  imports `adaptdg.loops.one_d` lazily. `RunResult.extra`: `cells`, `last_chemistry`, `chemistry_centres`, `edges`.
  Equality (throwaway script outside the repo, fenicsx python): source driver code vs the glue, `np.array_equal` on
  every recorded array (final x, edges, Cl/K/Ca/Na, mean cells, per-step cells, solved meshes, transported,
  transported on the chemistry grid, reacted, every operator solve incl. indicators, every marking, chemistry
  inputs/outputs, final snapshot): Engesgaard uniform 40 steps (2623 arrays), seeded variation N=87, dt=658.9 (1648),
  exchange Pe=100 100 cells 900 steps (161399), Pe=1e4 1000 cells 900 steps (162522), seeded variation 70 cells
  dt=0.4997 300 steps (51215): 0 differences.
- MoMaS Easy 2D family (`coupling_momas`): entry point `run_reactive_transport_momas(settings, engine, backend="adaptdg")`.
  Unlike the other families the loop builds the chemistry engine for its own chemistry grid, so `ChemistryHooksMomas` carries
  `spec`, an `open_chemistry(materials, representative_volume_l, *, concentration_scale, zero_tolerance, anchor_mode)`
  factory and `inlet_mobile(*, concentration_scale)`; `chemistry_hooks_momas_from_engine(model)` (`EasyModel` or spec.json path)
  reproduces `adap.py`/`coupled.py`: `FastAnchorMomasPhreeqcRM` (new `engines/momas_fast`, verbatim `chemistry_fast.py`, site
  re-anchoring with one END) per run and a `MomasEasyPhreeqcRM` inlet reservoir (injection/leaching totals) closed after reading
  its mobile snapshot. `RunSettingsMomas` (`kc, regime, dt, end_time, save_times, chem_volume_l, label, adaptivity, uniform,
  checkpoint_*`): `adaptivity=AdaptivitySettingsMomas(...)` -> ADAP run (`adaptdg.momas.loop.run`), `None` -> uniform DG1 run
  (`UniformSettingsMomas`, `coupled_momas.run_coupled` with the Darcy mesh and square groups of `run_momas2d.py`).
  `RunResult.raw` is the source dict `{geometry, saved, stats}`. Backends implement `run_momas` (`TransportBackendMomas`).
  Equality: bitwise, see adaptdg DESIGN.md piece 8 (5 cases, 0 differences). MoMaS is compared with published maps only; no
  reference data or comparison code from other codes is included.
- Case 4 family (`coupling_case4`): entry point `run_reactive_transport_case4(settings, engine=None, backend="adaptdg")`. Option (b)
  of adaptdg DESIGN.md piece 9: a THIN STEP LOOP in the glue (`run_step_loop`) that reproduces only the numerical loop of
  `methods/case4dev/run_case4_dg.py::main` (dt rule via `next_dt`, output-time shortening, `advance_case4_step`, the per-step
  records and diagnostics: element inventories, cumulative boundary balance, BDF2 offsets, positivity aggregation, boundary
  and outlet arrays, nodal values, transport edges). Not reproduced: argparse, SQLite history, flock, code hashes, checkpoint
  writes (PHREEQC RAW dumps) and resume, progress printing (a `progress` callback replaces it). `ChemistryHooksCase4` carries the
  engine (`Case4Chemistry`), the `Case4Model` namespace (`VM_M3_MOL`, `darcy_flux_m_s`, `ReactorVolumeBasis`, `evolve_porosity`
  of asrtm-dg), the column length and `install_clog_threshold` (verbatim `_install_clog_threshold`, engine side). The loop wraps
  the engine in `TimedChemistry` (verbatim): the Na balance and `time_override_s` (exact midpoint time with a variable dt) enter the
  records and the kinetic call, so they are part of the numerics, not only diagnostics. The backend (`run_case4`) builds the
  transport object with the same branch order as the driver (ASFEM, BDF2, ADAP persistent/fast, uniform_fine, coarse DG1, FV0,
  DG1 history, variable-dt DG1) and passes `advance_case4_step` bound to the model; another transport plugs in with `run_case4`
  (`TransportBackendCase4`) and may reuse `run_step_loop`. `RunResult.raw = {rows, components, edges_m, summary}`; row 0 is the
  initial state; each row has the columns of the driver's history table (arrays copied; `retain_rows=False` + `step_callback`
  for long runs). Supported driver paths: `--transport dg|adap|adap_fast|uniform_fine|adap_asfem`, `--time-scheme be|bdf2`,
  `--history mean|dg1|fv0`, all positivity variants, `--transport-cells`, `--reaction-update`, `--tvb-m`, `--adap-positivity`,
  `--dt-rule fixed|courant` with `--output-years`, `--geometry-update`, `--clog-porosity`, `adap_*`/`asfem_*`. NOT supported:
  `--case b1` (needs `chemistry_b1`, not extracted to asrtm-dg), more than 80 cells (`Case4Chemistry` maps cell i to resident
  SOLUTION i+1; the driver's `chemistry_n.make_chemistry(cells, "single")` is not extracted: pass an own engine with the same
  interface), `--resume`, `--stop-after-steps`, checkpoint/history files. For N <= 80 the two mappings give bitwise identical
  states (verified below). Equality (throwaway script outside the repo, fenicsx python, serial): the source driver `main([...])`
  vs the glue, `np.array_equal` on every per-step quantity of the history rows (step, time, Darcy flux, porosity, concentrations,
  calcite, gypsum, nodal, boundary, outlet, transport edges), every record entry (timings excluded) and the summary worst-case
  diagnostics: DG1 N=80 20 steps (the example, 2220 items); DG0 `fv0` N=80 20 steps (2220); ADAP fast minmod max level 1 N=20 4
  steps (580); ADAP fast minmod_chem + proportional + reaction_midpoint (580); uniform_fine level 1 (580); DG1 minmod + TVB +
  proportional, 4 substeps, dt 10800 (1348); variable dt (courant + output year, 15 steps, 1690); ADAP persistent DOLFINx (445);
  ASFEM BDF2 (406); DG BDF2 (694); clogging + coarse transport 40->20 (760): 0 differences in all 11 setups (a negative control with a
  deliberately different option reports 1065 differences). Limits: short runs (<= 20 steps), checkpoint/resume not exercised.

## Key interface rule: water volume, not porosity
Chemistry receives the WATER VOLUME per cell (`theta * V`, m3 of water), never
porosity. Variable saturation (Richards) and fractured (mixed-dimension) cases
then fit the same interface: theta is whatever the flow model says. Dry cells
(water volume ~ 0) are handled by the activity mask, not by special cases in
the engine. Extensive quantities (moles) are preferred at the interface;
concentrations (mol/kgw) are converted with an explicit water volume.

## Modules
- `engine`: public entry. Re-exports the copied engines (below) and keeps the skeleton stub
  `ReactorPool` (COPY/MIX, `react(conc, water_volume, dt, mask=None) -> ReactionResult`),
  still unimplemented: the unified water-volume interface is a later step.
- `engines/`: verbatim copies of the PhreeqcRM wrappers: `engesgaard` (EngesgaardPhreeqcRM),
  `exchange` (CationExchangePhreeqcRM), `equilibrium_2d` (EquilibriumCalciteDolomite2DPhreeqcRM),
  `momas` + `momas_model` (MomasEasyPhreeqcRM, EasyModel), `case4` (Case4Chemistry).
- `native_output`: `call_quietly_unless_failed`.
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
- `mask`: which cells need chemistry. Still the skeleton stub: the source engines contain no
  activity-mask function (every cell is always reacted), so nothing was invented.

## Extraction plan from `phreeqnics`
Piece 3 (units + state + geometry) copied verbatim from asrtm-phreeqc-public @ a152b91;
numerics and field names unchanged, no unit harmonisation (canonical convention
undecided: mol/L water vs mol/kgw vs bulk mol/m3 coexist as in the source).

Piece 4 (chemistry engines) copied from asrtm-phreeqc-public @ a152b91 (`git rev-parse --short HEAD`):
chemistry.py, exchange_chemistry.py, equilibrium_chemistry_2d.py, momas/chemistry.py,
momas/model.py, porosity/case4.py, native_output.py. Numerics, class and method names unchanged.
Deviations from a pure copy:
- Imports: `asrtm_phreeqc.porosity(.geometry)` -> `asrtm_dg.geometry`; `native_output` -> `asrtm_dg.native_output`.
- Snapshot dataclasses and the two mineral-unit functions removed from the engine modules and
  imported from `asrtm_dg.state` / `asrtm_dg.units` (verified byte-for-byte identical by AST source
  comparison). Engine modules still re-export the unit functions. `POROSITY_2D` in
  `equilibrium_2d` is now imported from `asrtm_dg.units` (same value, 0.3).
- `case4.run_case4` omitted (it imported the unextracted `.coupling` driver).
- Unused `dataclass` imports dropped by ruff. phreeqcrm was already imported lazily everywhere.
- `case4` still reads `ASRTM_CASE4_DATA` at import time; no benchmark data or database is bundled.
  Engines take the PHREEQC database path from the caller.
Units issues observed (not changed): Engesgaard/exchange/2D engines take concentrations in mol/L
and use a fixed porosity argument at construction (no per-call water volume); minerals mol/kgw
(Engesgaard) vs mol/reactor (2D, Case 4); Case 4 `react` takes per-call porosity; MoMaS takes
dimensionless benchmark totals with `concentration_scale`.

### Case-specific, to be generalised later
- `ChemistrySnapshot`: `calcite`, `dolomite`, `carbonate`, `saturation_index_calcite`, `saturation_index_dolomite` (Engesgaard).
- `EquilibriumChemistry2DSnapshot`: same calcite/dolomite fields (2D showcase).
- `ExchangeChemistrySnapshot`: generic dicts, but source components are Ca/Cl/Na/K/N.
- `EasySnapshot`: MoMaS Easy layout (`surface`, `sites`, `spectator_mol_per_l`).
- `geometry.MINERAL_MOLAR_VOLUMES_M3_MOL`: Calcite/Dolomite keys.
- `units.POROSITY_2D = 0.3` hard-coded in `mineral_moles_per_kgw_to_bulk_mol_m3_2d`.

Checklist:
- [x] Piece 4: `chemistry.py`, `exchange_chemistry.py`, `equilibrium_chemistry_2d.py`, `momas/chemistry.py`, `porosity/case4.py` -> `engines/*` (a152b91).
- [ ] `transfer.py` -> `transfer.py` (strip dolfinx; arrays + mapping only).
- [ ] `transfer_2d.py` -> `transfer.py` (same, 2D mapping).
- [ ] Replace porosity arguments by water volume throughout.
- [x] Piece 3: chemistry units, reactor volume basis, snapshot state (a152b91).
- [ ] Add `units` tests, then regression tests against the legacy results.

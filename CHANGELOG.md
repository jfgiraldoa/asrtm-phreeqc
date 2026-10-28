# Changelog

All notable changes are documented here. Format: Keep a Changelog;
versioning: Semantic Versioning.

## [Unreleased]

### Added
- Case 4 (porosity change, Xie B2) glue (`coupling_case4`): `RunSettingsCase4` (options and defaults of `run_case4_dg.py`),
  `ChemistryHooksCase4`, `chemistry_hooks_case4_from_engine`, `TransportBackendCase4` and
  `run_reactive_transport_case4(settings, engine=None, backend="adaptdg")` with a thin step loop (`run_step_loop`) that
  reproduces the numerical loop of the driver (no SQLite, flock, hashes, resume or CLI); the adaptdg backend gains
  `run_case4` on top of `adaptdg.case4`. Bitwise equal to the source driver on DG1, DG0, ADAP (persistent, fast, ASFEM),
  uniform fine, BDF2, variable dt, clogging and coarse transport. Other APIs unchanged.
- MoMaS Easy 2D glue (`coupling_momas`): `RunSettingsMomas`, `AdaptivitySettingsMomas`, `UniformSettingsMomas`, `ChemistryHooksMomas`,
  `chemistry_hooks_momas_from_engine`, `TransportBackendMomas` and `run_reactive_transport_momas(settings, engine, backend="adaptdg")`
  (ADAP and uniform DG1 runs); the adaptdg backend gains `run_momas`; `engines.momas_fast.FastAnchorMomasPhreeqcRM` (copied from
  `methods/momas2d/chemistry_fast.py`). Bitwise equal to the source `adap.py` / `coupled.py` drivers. Other APIs unchanged.
- 1D glue (`coupling_1d`): `RunSettings1D`, `AdaptivitySettings1D` (mirror of `adaptdg.loop_1d.Adap1DSettings`,
  `.uniform(cells)` for adaptivity off), `ChemistryHooks1D`, `chemistry_hooks_1d_from_engine` (Engesgaard, cation
  exchange), `TransportBackend1D` and `run_reactive_transport_1d(settings, engine, backend="adaptdg")`; the adaptdg
  backend gains `run_1d` on top of `adaptdg.loop_1d.Adap1DRun` (lazy import, no dolfinx). The 2D API is unchanged.
  Bitwise equal to the source drivers `run_engesgaard_rm_uniform.py` and `run_adap_exchange.py`.
- `coupling` glue: `ChemistryHooks`, `RunSettings`, `AdaptivitySettings`, `RunResult`, the
  `TransportBackend` protocol, a backend registry (`register_backend`/`get_backend`),
  `chemistry_hooks_from_engine` and `run_reactive_transport(settings, engine, backend="adaptdg")`.
- `backends.adaptdg_backend`: default backend on top of `adaptdg.loop.run_adaptive_loop_2d`
  (adaptdg is an optional dependency imported lazily); results are bitwise-equal to the original
  2D calcite-dolomite driver of ASRTM-PHREEQC.
- PhreeqcRM engines (Engesgaard, cation exchange, 2D equilibrium, MoMaS Easy, Case 4) in
  `asrtm_dg.engines`, re-exported by `asrtm_dg.engine`, plus `native_output`, copied from
  ASRTM-PHREEQC (asrtm-phreeqc-public @ a152b91) with tests; bitwise-equal to the source.
- `geometry` (ReactorVolumeBasis, evolve_porosity), mineral unit conversions in
  `units` and snapshot dataclasses in `state`, copied unchanged from
  ASRTM-PHREEQC (asrtm-phreeqc-public @ a152b91), with tests.

### Changed
- Removed guessed stubs `mol_kgw_to_mol_m3`/`mol_m3_to_mol_kgw`; the skeleton
  `ChemistrySnapshot` is replaced by the source (Engesgaard) dataclass.

## [0.0.1] - unreleased

### Added
- Package skeleton with stub modules (engine, state, units, transfer, mask),
  tests and CI/release workflows.

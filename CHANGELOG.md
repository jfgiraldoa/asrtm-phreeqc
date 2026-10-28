# Changelog

All notable changes are documented here. Format: Keep a Changelog;
versioning: Semantic Versioning.

## [Unreleased]

### Added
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

# Changelog

All notable changes are documented here. Format: Keep a Changelog;
versioning: Semantic Versioning.

## [Unreleased]

### Added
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

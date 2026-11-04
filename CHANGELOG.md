# Changelog

All notable changes are documented here. Format: Keep a Changelog;
versioning: Semantic Versioning.

## [Unreleased]

### Changed
- Imports follow the new `adaptdg` subpackages (`adaptdg.loops`, `adaptdg.momas`); needs `adaptdg` 0.1.0 or later.
- `adaptdg` is installed at the tag `v0.1.1` (`environment.yml`, CI, README, docs), not at the latest `main`; move the tag on purpose when a new `adaptdg` release is adopted.

### Added
- 2D front example and glue: `RunSettings` gains `history_policy` (`"rebuild"` or `"f2a"`), `f2a_options` and `fast`, passed
  to `adaptdg.loops.two_d.run_adaptive_loop_2d`; defaults unchanged. `examples/front2d_calcite_dolomite` now uses the F2A
  history policy and the fast path, as the `run.sh` of the paper driver (`--no-f2a`, `--no-fast` and `--resume` switches;
  `RESUME=--resume`, `EXTRA=...` in `run.sh`). Fixes the previous example, which ran without F2A: its mesh differed from
  the script from the first rebuild at step 9 (3754 against 4429 triangles). Verified at chemistry grid 200, 160 steps
  (7042 datasets, identical triangulations): bitwise equal to the script for F2A with and without `--fast` and for
  `--no-f2a` with and without `--fast`; a resumed run is bitwise equal to the script resumed alike and differs from an
  uninterrupted run by round-off (about 1e-11 in concentrations, 3e-10 in minerals, after 8 further steps). Needs the
  adaptdg commit that adds F2A and the fast path.
- CI: `e2e` job (conda: fenics-dolfinx 0.11, phreeqcrm; `adaptdg` from GitHub) that runs the full test suite, so the 2D, 1D and MoMaS
  end-to-end tests run, and smoke-runs the Engesgaard and cation-exchange examples; the Case 4 end-to-end tests stay skipped
  (benchmark inputs not redistributed).
- User layer: `examples/` with five examples (`engesgaard_1d`, `cation_exchange_1d`, `front2d_calcite_dolomite`,
  `case4_porosity`, `momas2d`), each with README, `run.sh` and a `run.py` runner that calls the glue
  (`run_reactive_transport`, `run_reactive_transport_1d`, `run_reactive_transport_momas`, `run_reactive_transport_case4`);
  minimal `plot.py` for the two 1D cases and MoMaS; `run_from_json.py` with `problem.json` and `numerics.json`
  (1D cation-exchange column at Pe = 1e4, adaptive); bundled USGS `data/database/phreeqc.dat` (public domain);
  `environment.yml`; `tests/test_examples.py`. Output files and array layouts follow the ASRTM-PHREEQC example
  scripts. Results equal those scripts bitwise for Engesgaard, cation exchange, `run_from_json.py`, Case 4 and MoMaS;
  the 2D front equals the script run with `--no-f2a` and without `--fast` (see the 2D entry below for F2A and the fast path).
- README rewritten in the structure of the ASRTM-PHREEQC repository; the glue documentation moved to `docs/USAGE.md`.
- `CITATION.cff` in the reference style; `.gitignore` gains `out/` and `data/external/`.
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
- 1D glue (`coupling_1d`): `RunSettings1D`, `AdaptivitySettings1D` (mirror of `adaptdg.loops.one_d.Adap1DSettings`,
  `.uniform(cells)` for adaptivity off), `ChemistryHooks1D`, `chemistry_hooks_1d_from_engine` (Engesgaard, cation
  exchange), `TransportBackend1D` and `run_reactive_transport_1d(settings, engine, backend="adaptdg")`; the adaptdg
  backend gains `run_1d` on top of `adaptdg.loops.one_d.Adap1DRun` (lazy import, no dolfinx). The 2D API is unchanged.
  Bitwise equal to the source drivers `run_engesgaard_rm_uniform.py` and `run_adap_exchange.py`.
- `coupling` glue: `ChemistryHooks`, `RunSettings`, `AdaptivitySettings`, `RunResult`, the
  `TransportBackend` protocol, a backend registry (`register_backend`/`get_backend`),
  `chemistry_hooks_from_engine` and `run_reactive_transport(settings, engine, backend="adaptdg")`.
- `backends.adaptdg_backend`: default backend on top of `adaptdg.loops.two_d.run_adaptive_loop_2d`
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

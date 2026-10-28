"""Tests of the Case 4 glue. The end-to-end test needs adaptdg, dolfinx, phreeqcrm and ASRTM_CASE4_DATA (folder with
phreeqc_database.txt and initial_solutions.phrq of the Xie et al. 2015 benchmark); everything else runs in the pure
environment."""

import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import asrtm_dg
from asrtm_dg import coupling
from asrtm_dg.coupling import RunResult, register_backend
from asrtm_dg.coupling_case4 import (
    ChemistryHooksCase4,
    RunSettingsCase4,
    TransportBackendCase4,
    run_reactive_transport_case4,
    run_step_loop,
)

YEAR_S = 365.25 * 86400.0
NAMES = ("C", "Ca", "S", "Na")


class FakeChemistry:
    cells = 4
    components = NAMES
    component_index = {n: i for i, n in enumerate(NAMES)}
    inlet = np.ones(4)

    def __init__(self):
        self.concentrations = np.full((4, self.cells), 1e-3)
        self.minerals_mol = {"Calcite": np.full(self.cells, 0.1), "Gypsum": np.zeros(self.cells)}
        self.react_calls = []

    def react(self, concentrations, porosity, minerals, time_s, dt_s):
        self.react_calls.append((time_s, dt_s))
        balance = {e: {"absolute_mol_per_reactor": np.zeros(self.cells), "relative": np.zeros(self.cells)}
                   for e in ("C", "Ca", "S")}
        return concentrations.copy(), {k: v.copy() for k, v in minerals.items()}, balance


def _model():
    return SimpleNamespace(VM_M3_MOL={"Calcite": 3.7e-5, "Gypsum": 7.4e-5}, darcy_flux_m_s=lambda phi: 1e-5)


def _hooks(chem=None):
    chem = chem or FakeChemistry()
    return ChemistryHooksCase4(chemistry=chem, model=_model(), length_m=2.0)


@pytest.mark.parametrize("name,expected", [
    ("cells", 80), ("transport", "dg"), ("time_scheme", None), ("history", "dg1"), ("positivity", "local"),
    ("transport_cells", None), ("reaction_update", "additive"), ("tvb_m", 0.0),
    ("adap_positivity", "global_projection"), ("step_s", 21600.0),
    ("dt_rule", "fixed"), ("dt_max", None), ("dt_growth", 1.5), ("output_years", None), ("substeps", 6),
    ("geometry_update", "after_transport"), ("clog_porosity", None), ("adap_max_level", 3),
    ("adap_theta", 0.5), ("adap_max_solves", 2), ("adap_coarsen_tolerance", 1e-3),
    ("asfem_tolerance", 1e-2), ("asfem_norm", "paper"), ("asfem_max_solves", 6),
    ("asfem_resolution", None), ("asfem_bounds", None),
])
def test_defaults_mirror_run_case4_dg_argparse(name, expected):
    # Expected values hard-coded from the argparse defaults of methods/case4dev/run_case4_dg.py (a152b91).
    assert getattr(RunSettingsCase4(steps=1), name) == expected


def test_years_and_steps_default_to_none():
    fields = RunSettingsCase4.__dataclass_fields__
    assert fields["years"].default is None and fields["steps"].default is None


def test_derived_quantities_follow_the_driver():
    s = RunSettingsCase4(steps=20)
    assert (s.varying, s.adaptive, s.total_steps, s.horizon_s, s.target_times_s) == (False, False, 20, 20 * 21600.0, [])
    s = RunSettingsCase4(years=0.014)
    assert s.total_steps == int(np.ceil(0.014 * YEAR_S / 21600.0 - 1e-9))
    s = RunSettingsCase4(years=1.0, dt_rule="courant", dt_max=43200.0, output_years=(0.5, 2.0 - 1.0))
    assert s.varying and s.total_steps is None and s.target_times_s == [0.5 * YEAR_S, YEAR_S]
    assert RunSettingsCase4(steps=1, transport="uniform_fine").adaptive


@pytest.mark.parametrize("kwargs", [
    dict(),  # neither years nor steps
    dict(steps=1, years=1.0),
    dict(steps=0),
    dict(steps=1, cells=1),
    dict(steps=1, substeps=3),
    dict(steps=1, positivity="local_fct"),
    dict(steps=1, dt_rule="courant", dt_max=43200.0),  # needs years
    dict(years=1.0, dt_rule="courant"),  # needs dt_max
    dict(years=1.0, dt_max=43200.0),  # dt_max only with courant
    dict(years=1.0, dt_rule="courant", dt_max=100.0),  # below step_s
    dict(years=1.0, output_years=(2.0,)),  # beyond the horizon
    dict(years=1.0, output_years=(0.5,), transport="adap"),
    dict(steps=1, time_scheme="bdf2", history="mean"),
    dict(steps=1, time_scheme="bdf2", transport="uniform_fine"),
    dict(steps=1, transport="nonsense"),
])
def test_invalid_settings_are_rejected_as_in_the_driver(kwargs):
    with pytest.raises(ValueError):
        RunSettingsCase4(**kwargs)


def test_engine_cells_must_match_settings():
    with pytest.raises(ValueError, match="cells"):
        run_reactive_transport_case4(RunSettingsCase4(steps=1, cells=80), _hooks(), backend=_Recorder())


class _Recorder:
    seen = None

    def run_case4(self, hooks, settings):
        _Recorder.seen = (hooks, settings)
        return RunResult(backend="fake", raw={"rows": []}, n_steps=0)


def test_fake_backend_can_be_plugged_without_touching_asrtm_dg():
    assert isinstance(_Recorder(), TransportBackendCase4)
    register_backend("test-recorder-case4", _Recorder)
    settings, hooks = RunSettingsCase4(steps=2, cells=4), _hooks()
    result = run_reactive_transport_case4(settings, hooks, backend="test-recorder-case4")
    assert result.backend == "fake" and _Recorder.seen == (hooks, settings)
    assert run_reactive_transport_case4(settings, hooks, backend=_Recorder()).backend == "fake"


def test_backend_without_case4_support_is_rejected():
    class Only2D:
        def run(self, hooks, settings):
            return RunResult(backend="x", raw=None, n_steps=0)

    with pytest.raises(TypeError, match="Case 4"):
        run_reactive_transport_case4(RunSettingsCase4(steps=1, cells=4), _hooks(), backend=Only2D())


class FakeTransport:
    """Minimal duck type of the DG1 history backend (``solver.nodal``, ``substep_log``, ``step``)."""

    def __init__(self, chem):
        self.chem, self.substep_log = chem, []
        self.solver = SimpleNamespace(nodal=np.zeros((4, 4, 2)))

    def step(self, state, flux):
        entry = {"balance": {n: {"net_boundary_moles_per_m2": 1.0, "outlet_concentration_mol_l": 2.0}
                             for n in NAMES},
                 "positivity": {n: {"min_mean_raw": 0.5, "max_mean_correction_mol_l": 0.0,
                                    "moved_inventory_mol_m2": 0.0, "cells_fixed": 0, "cells_scaled": 0}
                                for n in NAMES}}
        self.substep_log.append(entry)
        return state.concentrations_mol_l, {"balance_relative": {n: 0.0 for n in NAMES}}


class FakeState:
    def __init__(self, porosity, concentrations, minerals):
        self.porosity, self.concentrations_mol_l, self.minerals_mol_per_reactor = porosity, concentrations, minerals


def test_thin_loop_order_and_records_with_fake_transport():
    chem = FakeChemistry()
    hooks = _hooks(chem)
    calls = []

    def advance(chemistry, state, transport, *, step, time_step_s, strang_substeps, geometry_update):
        calls.append((step, time_step_s, strang_substeps, geometry_update))
        for _ in range(strang_substeps):
            transport.step(state, 1e-5)
        chemistry.react(state.concentrations_mol_l, state.porosity, state.minerals_mol_per_reactor,
                        (step - 0.5) * time_step_s, time_step_s)
        return state, {"darcy_flux_m_s": 1e-5, "reaction_element_balance_max_absolute_mol_per_reactor":
                       {e: 0.0 for e in ("C", "Ca", "S", "Na")},
                       "transport_component_balance_max_relative": {n: 0.0 for n in NAMES}}

    progress = []
    settings = RunSettingsCase4(steps=3, cells=4, substeps=2, step_s=100.0,
                                progress=lambda k, n, row: progress.append((k, n, row["step"])))
    result = run_step_loop(
        hooks, settings, FakeTransport(chem), advance=advance,
        initial_state=lambda c: FakeState(np.full(c.cells, 0.35), c.concentrations.copy(),
                                          {k: v.copy() for k, v in c.minerals_mol.items()}),
        next_dt=None, backend_name="fake")
    assert calls == [(k, 100.0, 2, "after_transport") for k in (1, 2, 3)]
    assert progress == [(1, 3, 1), (2, 3, 2), (3, 3, 3)]
    rows = result.raw["rows"]
    assert [r["step"] for r in rows] == [0, 1, 2, 3] and result.n_steps == 3 and result.final_time == 300.0
    assert rows[0]["nodal"].shape == (4, 4, 2) and rows[0]["boundary_net_mol_m2"] is None
    assert np.array_equal(rows[1]["boundary_net_mol_m2"], np.full(4, 2.0))   # 2 substeps x 1.0
    assert rows[1]["outlet_mol_l"].shape == (2, 4)
    rec = rows[1]["record"]
    assert rec["time_s"] == 100.0 and rec["dt_s"] == 100.0 and "seconds" in rec
    assert set(rec["cumulative_balance"]) == set(NAMES) and "last_substep_transport_balance" not in rec
    assert result.raw["summary"]["finished"] and result.raw["summary"]["completed_steps"] == 3
    assert chem.react_calls == [(50.0, 100.0), (150.0, 100.0), (250.0, 100.0)]  # midpoint kinetic call


def test_thin_loop_retain_rows_false_keeps_last_row_and_calls_callback():
    chem = FakeChemistry()
    seen = []

    def advance(chemistry, state, transport, *, step, time_step_s, strang_substeps, geometry_update):
        for _ in range(strang_substeps):
            transport.step(state, 1e-5)
        return state, {"darcy_flux_m_s": 1e-5, "reaction_element_balance_max_absolute_mol_per_reactor":
                       {e: 0.0 for e in NAMES}, "transport_component_balance_max_relative": {n: 0.0 for n in NAMES}}

    settings = RunSettingsCase4(steps=2, cells=4, substeps=2, retain_rows=False,
                                step_callback=lambda row: seen.append(row["step"]))
    result = run_step_loop(
        _hooks(chem), settings, FakeTransport(chem), advance=advance,
        initial_state=lambda c: FakeState(np.full(c.cells, 0.35), c.concentrations.copy(),
                                          {k: v.copy() for k, v in c.minerals_mol.items()}),
        next_dt=None, backend_name="fake")
    assert seen == [0, 1, 2] and [r["step"] for r in result.raw["rows"]] == [2]


def test_other_apis_are_unchanged():
    for name in ("run_reactive_transport", "run_reactive_transport_1d", "run_reactive_transport_momas",
                 "RunSettings", "RunSettings1D", "RunSettingsMomas"):
        assert hasattr(asrtm_dg, name)
    assert "run_case4" not in dir(coupling.TransportBackend)


def _run_isolated(code):
    src = str(Path(__file__).resolve().parents[1] / "src")
    subprocess.run([sys.executable, "-c", code], check=True, env=dict(os.environ, PYTHONPATH=src))


def test_import_isolation():
    code = (
        "import sys, asrtm_dg, asrtm_dg.coupling_case4, asrtm_dg.backends.adaptdg_backend\n"
        "bad = [m for m in ('adaptdg', 'dolfinx', 'phreeqcrm', 'scipy') if m in sys.modules]\n"
        "assert not bad, bad\n"
    )
    _run_isolated(code)


def test_missing_adaptdg_gives_clear_error_for_case4():
    code = (
        "import sys; sys.modules['adaptdg'] = None\n"
        "import asrtm_dg\n"
        "try:\n    asrtm_dg.get_backend('adaptdg').run_case4(None, None)\n"
        "except ImportError as e:\n    assert 'adaptdg' in str(e) and 'extra' in str(e)\n"
        "else:\n    raise SystemExit('no ImportError')\n"
    )
    _run_isolated(code)


def test_end_to_end_case4_dg1_and_fv0():
    pytest.importorskip("adaptdg.case4.coupling")
    pytest.importorskip("dolfinx")
    pytest.importorskip("phreeqcrm")
    if not os.environ.get("ASRTM_CASE4_DATA"):
        pytest.skip("ASRTM_CASE4_DATA not set")
    for kwargs in (dict(), dict(history="fv0")):
        settings = RunSettingsCase4(cells=20, steps=3, **kwargs)
        result = run_reactive_transport_case4(settings)   # new Case4Chemistry(20), default backend adaptdg
        assert result.backend == "adaptdg" and result.n_steps == 3
        rows = result.raw["rows"]
        assert [r["step"] for r in rows] == [0, 1, 2, 3]
        assert rows[-1]["time_s"] == 3 * 21600.0 and np.all(np.isfinite(rows[-1]["concentrations"]))
        assert np.any(rows[-1]["porosity"] != 0.35)  # porosity evolves
        assert result.raw["summary"]["worst"]["cumulative_relative_defect"]["C"] < 1e-8

"""Tests of the MoMaS glue. The end-to-end test needs adaptdg, dolfinx, phreeqcrm and ASRTM_MOMAS_SPEC
(path to examples/momas2d/spec.json of asrtm-phreeqc-public); everything else runs in the pure environment."""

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
from asrtm_dg.coupling_momas import (
    AdaptivitySettingsMomas,
    ChemistryHooksMomas,
    RunSettingsMomas,
    TransportBackendMomas,
    UniformSettingsMomas,
    chemistry_hooks_momas_from_engine,
    run_reactive_transport_momas,
)

SPEC = {"materials": {"A": {"phi": 0.25}, "B": {"phi": 0.5}}, "time": {"snapshots": [1.0], "injection_ends": 2.0}}


class FakeModel:
    spec = SPEC
    chemistry = {"injection_aqueous_total": [1, 2, 3, 4], "leaching_aqueous_total": [0, 1, 0, 0]}


class FakeEngine:
    calls = []

    def __init__(self, model, materials, **kwargs):
        FakeEngine.calls.append((model, tuple(materials), kwargs))
        self.snapshot = SimpleNamespace(mobile=np.zeros((len(materials), 4)))

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


class FakeReservoir(FakeEngine):
    def __init__(self, model, materials, **kwargs):
        super().__init__(model, materials, **kwargs)
        self.snapshot = SimpleNamespace(mobile=np.array(kwargs["initial_totals"], dtype=float))


def _hooks():
    FakeEngine.calls = []
    return chemistry_hooks_momas_from_engine(FakeModel(), engine_class=FakeEngine, reservoir_class=FakeReservoir)


def test_defaults_mirror_source_options():
    a = AdaptivitySettingsMomas()
    assert (a.solves, a.theta, a.eligibility_factor, a.epsilon_chem, a.tie_tolerance) == (3, 0.5, 0.24, 0.5, 0.35)
    assert (a.vms, a.history, a.rebuild_every, a.kb, a.remap, a.marking) == (
        False, "persistent", 8, None, "linear", "union")
    assert (a.norm_phi, a.cap_before, a.sing_radius, a.sing_min_size) == (True, False, 0.0, 0.0)
    u = UniformSettingsMomas()
    assert (u.chem, u.penalty, u.anchor_mode, u.history, u.concentration_scale, u.zero_tolerance) == (
        "square", 20.0, "one_end", "dg1", 1e-6, 1e-16)
    s = RunSettingsMomas()
    assert (s.kc, s.regime, s.dt, s.end_time, s.chem_volume_l, s.adaptivity) == (
        4, "dispersive", 0.0125, 10.0, 10.0, None)


def test_hooks_reproduce_engine_and_reservoir_construction():
    hooks = _hooks()
    assert isinstance(hooks, ChemistryHooksMomas) and hooks.spec is SPEC
    materials = np.array(["A", "B"])
    hooks.open_chemistry(materials, np.full(2, 10.0), concentration_scale=1e-6, zero_tolerance=1e-16,
                         anchor_mode="one_end")
    model, mats, kwargs = FakeEngine.calls[0]
    assert mats == ("A", "B")
    assert np.array_equal(kwargs["representative_volume_l"], np.full(2, 10.0))
    assert (kwargs["concentration_scale"], kwargs["zero_tolerance"], kwargs["anchor_mode"]) == (1e-6, 1e-16, "one_end")
    inlet = hooks.inlet_mobile(concentration_scale=1e-6)
    _, mats, kwargs = FakeEngine.calls[1]
    assert mats == ("inlet", "inlet") and kwargs["concentration_scale"] == 1e-6
    assert np.array_equal(inlet, [[1, 2, 3, 4], [0, 1, 0, 0]])


def test_fake_backend_can_be_plugged_without_touching_asrtm_dg():
    seen = {}

    class RecordingBackend:
        def run_momas(self, hooks, settings):
            seen["hooks"], seen["settings"] = hooks, settings
            return RunResult(backend="fake", raw={"stats": {}}, n_steps=0)

    assert isinstance(RecordingBackend(), TransportBackendMomas)
    register_backend("test-recorder-momas", RecordingBackend)
    settings, hooks = RunSettingsMomas(kc=2), _hooks()
    result = run_reactive_transport_momas(settings, hooks, backend="test-recorder-momas")
    assert result.backend == "fake" and seen["settings"] is settings and seen["hooks"] is hooks
    assert run_reactive_transport_momas(settings, hooks, backend=RecordingBackend()).backend == "fake"


def test_backend_without_momas_support_is_rejected():
    class Only2D:
        def run(self, hooks, settings):
            return RunResult(backend="x", raw=None, n_steps=0)

    with pytest.raises(TypeError, match="MoMaS"):
        run_reactive_transport_momas(RunSettingsMomas(), _hooks(), backend=Only2D())


def test_other_apis_are_unchanged():
    for name in ("run_reactive_transport", "run_reactive_transport_1d", "RunSettings", "RunSettings1D"):
        assert hasattr(asrtm_dg, name)
    assert "run_momas" not in dir(coupling.TransportBackend)


def _run_isolated(code):
    src = str(Path(__file__).resolve().parents[1] / "src")
    subprocess.run([sys.executable, "-c", code], check=True, env=dict(os.environ, PYTHONPATH=src))


def test_import_isolation():
    code = (
        "import sys, asrtm_dg, asrtm_dg.coupling_momas, asrtm_dg.backends.adaptdg_backend\n"
        "bad = [m for m in ('adaptdg', 'dolfinx', 'phreeqcrm', 'scipy') if m in sys.modules]\n"
        "assert not bad, bad\n"
    )
    _run_isolated(code)


def test_missing_adaptdg_gives_clear_error_for_momas():
    code = (
        "import sys; sys.modules['adaptdg'] = None\n"
        "import asrtm_dg\n"
        "try:\n    asrtm_dg.get_backend('adaptdg').run_momas(None, None)\n"
        "except ImportError as e:\n    assert 'adaptdg' in str(e) and 'extra' in str(e)\n"
        "else:\n    raise SystemExit('no ImportError')\n"
    )
    _run_isolated(code)


def test_end_to_end_momas_uniform_and_adaptive():
    pytest.importorskip("adaptdg.loop_momas")
    pytest.importorskip("dolfinx")
    pytest.importorskip("phreeqcrm")
    spec = os.environ.get("ASRTM_MOMAS_SPEC")
    if not spec:
        pytest.skip("ASRTM_MOMAS_SPEC not set")
    for adaptivity in (AdaptivitySettingsMomas(solves=2), None):
        settings = RunSettingsMomas(kc=1, dt=0.025, end_time=0.05, save_times=(0.05,), adaptivity=adaptivity)
        result = run_reactive_transport_momas(settings, spec)
        assert result.backend == "adaptdg" and result.n_steps == 2 and result.final_time == 0.05
        assert 0.05 in result.raw["saved"] and result.extra["stats"]["max_site_defect"] < 1e-8

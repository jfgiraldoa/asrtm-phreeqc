"""Tests of the coupling glue. The end-to-end test needs adaptdg, dolfinx, phreeqcrm and
ASRTM_PHREEQC_DATABASE (path to phreeqc.dat); everything else runs in the pure environment."""

import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import asrtm_dg
from asrtm_dg import coupling
from asrtm_dg.coupling import (
    AdaptivitySettings,
    ChemistryHooks,
    RunResult,
    RunSettings,
    TransportBackend,
    chemistry_hooks_from_engine,
    get_backend,
    register_backend,
    run_reactive_transport,
)

SHAPE = (3, 4)  # (ny, nx)
NAMES = ("Ca", "C", "Cl", "Mg")


class FakeEngine:
    """Mimics the 2D engine interface without PHREEQC."""

    def __init__(self):
        n = SHAPE[0] * SHAPE[1]
        self.boundary = {name: 0.1 * (i + 1) for i, name in enumerate(NAMES)}
        self._snapshot = self._make({name: np.zeros(n) for name in NAMES})
        self.react_calls = []

    @staticmethod
    def _make(conc):
        n = SHAPE[0] * SHAPE[1]
        return SimpleNamespace(
            concentrations=conc, calcite=np.full(n, 2.0), dolomite=np.full(n, 3.0)
        )

    @property
    def snapshot(self):
        return self._snapshot

    def react(self, transported, *, time_step):
        self.react_calls.append((dict(transported), time_step))
        self._snapshot = self._make(
            {k: np.asarray(v).reshape(-1) for k, v in transported.items()}
        )
        return self._snapshot


def _settings(**kw):
    adaptivity = AdaptivitySettings(0.3, 0.5, 0.24, 0.35, (5, 5), 2)
    return RunSettings(
        lower=(0.0, 0.0), upper=(0.5, 0.5), chemistry_cells=(SHAPE[1], SHAPE[0]),
        time_step=1500.0, steps=3, diffusion=1e-9, velocity=(1e-5, -1e-5), degree=1,
        adaptivity=adaptivity, **kw,
    )


def test_hooks_from_engine_reproduce_driver_touchpoints():
    engine = FakeEngine()
    hooks = chemistry_hooks_from_engine(engine)
    assert hooks.components == NAMES and hooks.model_floor == 1.0e-20
    assert hooks.boundary == engine.boundary
    assert hooks.snapshot() is engine.snapshot
    inputs = {name: np.ones(SHAPE) for name in NAMES}
    out = hooks.react(inputs, 1500.0)
    assert out is engine.snapshot and engine.react_calls[0][1] == 1500.0
    seeds = hooks.seed_fields(out, SHAPE)
    assert seeds["Calcite"].shape == SHAPE and np.all(seeds["Dolomite"] == 3.0)
    areas = np.full(SHAPE, 0.5)
    n = SHAPE[0] * SHAPE[1]
    # Ca: calcite + dolomite; C: calcite + 2 dolomite; Mg: dolomite; Cl: none
    assert hooks.solid_inventory("Ca", out, SHAPE, areas) == pytest.approx((2 + 3) * 0.5 * n)
    assert hooks.solid_inventory("C", out, SHAPE, areas) == pytest.approx((2 + 6) * 0.5 * n)
    assert hooks.solid_inventory("Mg", out, SHAPE, areas) == pytest.approx(3 * 0.5 * n)
    assert hooks.solid_inventory("Cl", out, SHAPE, areas) == 0.0


def test_fake_backend_can_be_plugged_without_touching_asrtm_dg():
    seen = {}

    class RecordingBackend:
        def run(self, hooks, settings):
            seen["hooks"], seen["settings"] = hooks, settings
            hooks.react({name: np.ones(SHAPE) for name in hooks.components}, settings.time_step)
            return RunResult(backend="fake", raw="payload", n_steps=1, final_time=1500.0)

    assert isinstance(RecordingBackend(), TransportBackend)
    register_backend("test-recorder", RecordingBackend)
    assert "test-recorder" in coupling.available_backends()
    engine = FakeEngine()
    settings = _settings()
    result = run_reactive_transport(settings, engine, backend="test-recorder")
    assert result.raw == "payload" and result.backend == "fake"
    assert seen["settings"] is settings and isinstance(seen["hooks"], ChemistryHooks)
    assert len(engine.react_calls) == 1
    # a backend object and ready-made hooks are accepted too
    hooks = chemistry_hooks_from_engine(engine)
    assert run_reactive_transport(settings, hooks, backend=RecordingBackend()).n_steps == 1
    assert seen["hooks"] is hooks


def test_history_policy_and_fast_are_passed_to_the_adaptdg_loop():
    pytest.importorskip("adaptdg")
    from asrtm_dg.backends.adaptdg_backend import AdaptdgBackend

    backend, seen = AdaptdgBackend(), {}
    real = backend._loop

    def fake_loop(*args, **kwargs):
        seen.update(kwargs)
        return SimpleNamespace(steps=())

    backend._loop = SimpleNamespace(
        ChemistryCallbacks2D=real.ChemistryCallbacks2D, LoopSettings2D=real.LoopSettings2D,
        run_adaptive_loop_2d=fake_loop)
    hooks = chemistry_hooks_from_engine(FakeEngine())
    backend.run(hooks, _settings())
    assert seen["history_policy"] == "rebuild" and seen["fast"] is False and seen["f2a_options"] is None
    backend.run(hooks, _settings(history_policy="f2a", fast=True, f2a_options="options"))
    assert seen["history_policy"] == "f2a" and seen["fast"] is True and seen["f2a_options"] == "options"


def test_unknown_backend_and_bad_factory():
    with pytest.raises(KeyError, match="no-such-backend"):
        get_backend("no-such-backend")
    with pytest.raises(TypeError):
        register_backend("bad", "not callable")


def test_adaptdg_is_registered_but_lazy():
    assert "adaptdg" in coupling.available_backends()


def test_missing_adaptdg_gives_clear_error():
    code = (
        "import sys; sys.modules['adaptdg'] = None; sys.modules['adaptdg.loops.two_d'] = None\n"
        "import asrtm_dg\n"
        "try:\n    asrtm_dg.get_backend('adaptdg')\n"
        "except ImportError as e:\n    assert 'adaptdg' in str(e) and 'extra' in str(e)\n"
        "else:\n    raise SystemExit('no ImportError')\n"
    )
    _run_isolated(code)


def _run_isolated(code):
    src = str(Path(__file__).resolve().parents[1] / "src")
    env = dict(os.environ, PYTHONPATH=src)
    subprocess.run([sys.executable, "-c", code], check=True, env=env)


def test_import_isolation():
    code = (
        "import sys, asrtm_dg, asrtm_dg.coupling, asrtm_dg.backends.adaptdg_backend\n"
        "bad = [m for m in ('adaptdg', 'dolfinx', 'phreeqcrm') if m in sys.modules]\n"
        "assert not bad, bad\n"
    )
    _run_isolated(code)


def test_end_to_end_adaptdg_backend_matches_direct_loop():
    pytest.importorskip("adaptdg")
    pytest.importorskip("dolfinx")
    pytest.importorskip("phreeqcrm")
    database = os.environ.get("ASRTM_PHREEQC_DATABASE")
    if not database:
        pytest.skip("ASRTM_PHREEQC_DATABASE not set")
    from adaptdg.loops.two_d import ChemistryCallbacks2D, LoopSettings2D, run_adaptive_loop_2d

    shape = (12, 12)

    def engine():
        return asrtm_dg.EquilibriumCalciteDolomite2DPhreeqcRM(shape=shape, database=database)

    adaptivity = AdaptivitySettings(0.3, 0.5, 0.24, 0.35, (5, 5), 2)
    settings = RunSettings(
        lower=(0.0, 0.0), upper=(0.5, 0.5), chemistry_cells=(12, 12), time_step=1500.0,
        steps=2, diffusion=7.07107e-10, velocity=(1e-5, -1e-5), degree=1,
        adaptivity=adaptivity, time_scheme="bdf2", left_inlet_y_min=0.4, top_inlet_x_max=0.1,
    )
    result = run_reactive_transport(settings, engine(), backend="adaptdg")
    assert result.backend == "adaptdg" and result.n_steps == 2
    assert result.final_time == pytest.approx(3000.0)

    eng = engine()
    direct = run_adaptive_loop_2d(
        LoopSettings2D(
            lower=(0.0, 0.0), upper=(0.5, 0.5), chemistry_cells=(12, 12), time_step=1500.0,
            steps=2, diffusion=7.07107e-10, velocity=(1e-5, -1e-5), degree=1,
            adaptivity=adaptivity, time_scheme="bdf2", left_inlet_y_min=0.4,
            top_inlet_x_max=0.1,
        ),
        ChemistryCallbacks2D(
            snapshot=lambda: eng.snapshot,
            react=lambda inputs, time_step: eng.react(inputs, time_step=time_step),
            boundary=eng.boundary,
        ),
        components=("Ca", "C", "Cl", "Mg"),
        model_floor=1.0e-20,
    )
    for a, b in zip(result.raw.steps, direct.steps):
        assert np.array_equal(a.triangles, b.triangles)
        assert np.array_equal(a.chemistry_result.calcite, b.chemistry_result.calcite)
        for name in NAMES:
            assert np.array_equal(
                a.chemistry_output_concentrations[name], b.chemistry_output_concentrations[name]
            )

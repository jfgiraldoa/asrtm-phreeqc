"""Tests of the 1D glue. The end-to-end test needs adaptdg (with loop_1d), phreeqcrm and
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
from asrtm_dg.coupling import RunResult, register_backend
from asrtm_dg.coupling_1d import (
    AdaptivitySettings1D,
    ChemistryHooks1D,
    RunSettings1D,
    TransportBackend1D,
    chemistry_hooks_1d_from_engine,
    run_reactive_transport_1d,
)

NAMES = ("Ca", "C", "Cl", "Mg")
CELLS = 6


class FakeEngine:
    """Mimics a 1D engine interface without PHREEQC."""

    def __init__(self):
        self.boundary = {name: 0.1 * (i + 1) for i, name in enumerate(NAMES)}
        self._snapshot = SimpleNamespace(concentrations={n: np.zeros(CELLS) for n in NAMES})
        self.react_calls = []

    @property
    def snapshot(self):
        return self._snapshot

    def react(self, transported, *, time_step):
        self.react_calls.append((dict(transported), time_step))
        self._snapshot = SimpleNamespace(
            concentrations={k: np.asarray(v).copy() for k, v in transported.items()}
        )
        return self._snapshot


def _settings(**kw):
    return RunSettings1D(
        lower=0.0, upper=0.5, chemistry_cells=CELLS, time_step=533.0, steps=3,
        diffusion=6.28125e-8, velocity=9.380863039399625e-6, **kw,
    )


def test_adaptivity_defaults_mirror_source_settings():
    a = AdaptivitySettings1D()
    assert (a.theta, a.epsilon_chem, a.eligibility_factor, a.tie_tolerance) == (0.3, 0.1, 0.24, 0.35)
    assert (a.initial_cells, a.first_step_solves, a.step_solves) == (4, 30, 3)
    assert (a.coarsen_tol, a.coarsen_interval, a.penalty, a.positivity) == (1e-3, 1, 8.0, "clip")


def test_uniform_adaptivity_is_the_engesgaard_driver_configuration():
    u = AdaptivitySettings1D.uniform(100)
    assert (u.initial_cells, u.first_step_solves, u.step_solves) == (100, 1, 1)
    assert (u.coarsen_tol, u.positivity, u.penalty) == (-1.0, "mixing", 8.0)


def test_hooks_from_engine_reproduce_driver_touchpoints():
    engine = FakeEngine()
    hooks = chemistry_hooks_1d_from_engine(engine, components=NAMES)
    assert hooks.components == NAMES and hooks.boundary == engine.boundary
    assert hooks.snapshot() is engine.snapshot
    out = hooks.react({n: np.ones(CELLS) for n in NAMES}, 533.0)
    assert out is engine.snapshot and engine.react_calls[0][1] == 533.0


def test_hooks_need_components_for_unknown_engines():
    with pytest.raises(TypeError, match="components"):
        chemistry_hooks_1d_from_engine(FakeEngine())


def test_default_components_follow_the_engine_class():
    from asrtm_dg.engines.engesgaard import TRANSPORTED_COMPONENTS, EngesgaardPhreeqcRM
    from asrtm_dg.engines.exchange import EXCHANGE_COMPONENTS, CationExchangePhreeqcRM

    for cls, comps in ((EngesgaardPhreeqcRM, TRANSPORTED_COMPONENTS),
                       (CationExchangePhreeqcRM, EXCHANGE_COMPONENTS)):
        engine = cls.__new__(cls)  # no PhreeqcRM needed: only attributes are read
        engine.boundary = {c: 1.0 for c in comps}
        engine._snapshot = None
        assert chemistry_hooks_1d_from_engine(engine).components == comps


def test_fake_backend_can_be_plugged_without_touching_asrtm_dg():
    seen = {}

    class RecordingBackend:
        def run(self, hooks, settings):
            raise AssertionError("2D entry not used")

        def run_1d(self, hooks, settings):
            seen["hooks"], seen["settings"] = hooks, settings
            hooks.react({n: np.ones(CELLS) for n in hooks.components}, settings.time_step)
            return RunResult(backend="fake", raw="payload", n_steps=1, final_time=533.0)

    assert isinstance(RecordingBackend(), TransportBackend1D)
    register_backend("test-recorder-1d", RecordingBackend)
    assert "test-recorder-1d" in coupling.available_backends()
    engine, settings = FakeEngine(), _settings()
    result = run_reactive_transport_1d(
        settings, chemistry_hooks_1d_from_engine(engine, components=NAMES),
        backend="test-recorder-1d",
    )
    assert result.raw == "payload" and seen["settings"] is settings
    assert isinstance(seen["hooks"], ChemistryHooks1D) and len(engine.react_calls) == 1
    assert run_reactive_transport_1d(
        settings, seen["hooks"], backend=RecordingBackend()
    ).backend == "fake"


def test_backend_without_1d_support_is_rejected():
    class Only2D:
        def run(self, hooks, settings):
            return RunResult(backend="x", raw=None, n_steps=0)

    hooks = chemistry_hooks_1d_from_engine(FakeEngine(), components=NAMES)
    with pytest.raises(TypeError, match="1D"):
        run_reactive_transport_1d(_settings(), hooks, backend=Only2D())


def test_2d_api_is_unchanged():
    for name in ("run_reactive_transport", "RunSettings", "ChemistryHooks", "AdaptivitySettings"):
        assert hasattr(asrtm_dg, name)
    assert "run_1d" not in dir(coupling.TransportBackend)


def _run_isolated(code):
    src = str(Path(__file__).resolve().parents[1] / "src")
    env = dict(os.environ, PYTHONPATH=src)
    subprocess.run([sys.executable, "-c", code], check=True, env=env)


def test_import_isolation():
    code = (
        "import sys, asrtm_dg, asrtm_dg.coupling_1d, asrtm_dg.backends.adaptdg_backend\n"
        "bad = [m for m in ('adaptdg', 'dolfinx', 'phreeqcrm', 'scipy') if m in sys.modules]\n"
        "assert not bad, bad\n"
    )
    _run_isolated(code)


def test_missing_adaptdg_gives_clear_error_in_1d():
    code = (
        "import sys; sys.modules['adaptdg'] = None\n"
        "import asrtm_dg\n"
        "try:\n    asrtm_dg.get_backend('adaptdg')\n"
        "except ImportError as e:\n    assert 'adaptdg' in str(e) and 'extra' in str(e)\n"
        "else:\n    raise SystemExit('no ImportError')\n"
    )
    _run_isolated(code)


def test_adaptdg_backend_with_fake_engine():
    pytest.importorskip("adaptdg.loops.one_d")
    engine = FakeEngine()
    engine.boundary = {n: 1.0 for n in NAMES}
    progress = []
    result = run_reactive_transport_1d(
        _settings(progress=lambda k, n, info: progress.append((k, n, info["cells"]))),
        chemistry_hooks_1d_from_engine(engine, components=NAMES),
    )
    assert result.backend == "adaptdg" and result.n_steps == 3
    assert result.final_time == pytest.approx(3 * 533.0)
    assert [p[:2] for p in progress] == [(1, 3), (2, 3), (3, 3)]
    assert len(engine.react_calls) == 3 and engine.react_calls[0][1] == 533.0
    assert result.extra["cells"] == [p[2] for p in progress]
    assert result.extra["last_chemistry"] is engine.snapshot
    assert result.extra["chemistry_centres"].shape == (CELLS,)


def test_end_to_end_both_engines_match_direct_adaptdg():
    pytest.importorskip("adaptdg.loops.one_d")
    pytest.importorskip("phreeqcrm")
    database = os.environ.get("ASRTM_PHREEQC_DATABASE")
    if not database:
        pytest.skip("ASRTM_PHREEQC_DATABASE not set")
    from adaptdg.loops.one_d import Adap1DRun, Adap1DSettings

    cases = (
        (asrtm_dg.EngesgaardPhreeqcRM, asrtm_dg.engines.engesgaard.TRANSPORTED_COMPONENTS,
         (0.0, 0.5, 533.0, 6.28125e-8, 9.380863039399625e-6), 5,
         AdaptivitySettings1D.uniform(20),
         Adap1DSettings(initial_cells=20, first_step_solves=1, step_solves=1,
                        coarsen_tol=-1.0, positivity="mixing")),
        (asrtm_dg.CationExchangePhreeqcRM, asrtm_dg.engines.exchange.EXCHANGE_COMPONENTS,
         (0.0, 0.08, 0.543216, 1e-7, 1.25e-4), 20, AdaptivitySettings1D(), Adap1DSettings()),
    )
    for cls, comps, (lo, up, dt, diff, vel), steps, adap, direct_settings in cases:
        settings = RunSettings1D(lower=lo, upper=up, chemistry_cells=20, time_step=dt,
                                 steps=steps, diffusion=diff, velocity=vel, adaptivity=adap)
        result = run_reactive_transport_1d(settings, cls(cells=20, database=database))
        chem = cls(cells=20, database=database)
        run = Adap1DRun(chem, comps, lo, up, 20, dt, diff, vel, direct_settings)
        last = None
        for _ in range(steps):
            last = run.step()
        assert np.array_equal(result.extra["edges"], last["edges_solved"])
        for c in comps:
            assert np.array_equal(
                result.extra["last_chemistry"].concentrations[c], chem.snapshot.concentrations[c]
            )

"""MoMaS Easy 2D glue between the asrtm-dg chemistry (``MomasEasyPhreeqcRM``) and a transport backend.

Neutral like :mod:`asrtm_dg.coupling`: no transport code, no dolfinx, no PhreeqcRM imports at module level.
The 2D calcite-dolomite and 1D entry points are untouched; the MoMaS family has its own entry point
:func:`run_reactive_transport_momas` because its settings, hooks and result differ: the chemistry engine is
built by the loop for every chemistry grid (one cell per square, A/B materials), so the hooks carry an engine
*factory* instead of a ready engine.

Two runs, as in the source (asrtm-phreeqc-public @ a152b91): the adaptive ADAP run (``methods/momas2d/adap.py``,
``RunSettingsMomas.adaptivity`` set) and the uniform DG1 coupled run (``methods/momas2d/run_momas2d.py`` over
``coupled.py::run_coupled``, ``adaptivity=None``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Protocol, Sequence, runtime_checkable

import numpy as np

from asrtm_dg.coupling import RunResult, get_backend


@dataclass(frozen=True)
class ChemistryHooksMomas:
    """What a MoMaS backend needs from the chemistry (structurally ``adaptdg.loop_momas.ChemistryMomas``).

    ``spec``: the benchmark spec dict (``EasyModel.spec``). ``open_chemistry(materials,
    representative_volume_l, *, concentration_scale, zero_tolerance, anchor_mode)`` returns a context manager
    yielding the engine for one chemistry cell per entry of ``materials``. ``inlet_mobile(*,
    concentration_scale)`` returns the (2, 4) mobile totals of the injection and leaching solutions.
    """

    spec: dict
    open_chemistry: Callable[..., Any]
    inlet_mobile: Callable[..., np.ndarray]


@dataclass(frozen=True)
class AdaptivitySettingsMomas:
    """Options of the ADAP run (mirror of the keyword arguments of ``adaptdg.loop_momas.run``, same defaults)."""

    solves: int = 3
    theta: float = 0.5
    eligibility_factor: float = 0.24
    epsilon_chem: float = 0.5
    tie_tolerance: float = 0.35
    vms: bool = False
    history: str = "persistent"  # "persistent" or "remap"
    rebuild_every: int = 8
    kb: int | None = None  # transport base mesh factor (None: kc)
    remap: str = "linear"  # "mean" or "linear"
    marking: str = "union"  # "union" or "reactive"
    norm_phi: bool = True
    cap_before: bool = False
    sing_radius: float = 0.0
    sing_min_size: float = 0.0


@dataclass(frozen=True)
class UniformSettingsMomas:
    """Options of the uniform DG1 coupled run (mirror of ``run_coupled`` / ``run_momas2d.py``, same defaults)."""

    chem: str = "square"  # "square" (one chemistry cell per square) or "triangle"
    penalty: float = 20.0
    anchor_mode: str = "one_end"
    history: str = "dg1"  # "dg1" or "dg0"
    concentration_scale: float = 1e-6
    zero_tolerance: float = 1e-16


@dataclass(frozen=True)
class RunSettingsMomas:
    """Neutral MoMaS 2D run description.

    Chemistry grid 21 kc x 10 kc squares (h = 0.1 / kc), ``regime`` "advective" or "dispersive", time step
    ``dt`` up to ``end_time``; ``save_times`` are the saved snapshot times (``end_time`` is always saved).
    ``chem_volume_l`` is the PHREEQC representative volume per chemistry cell [L]. ``adaptivity`` set: ADAP run;
    None: uniform DG1 run on the ``kc`` mesh with the options of ``uniform``. ``checkpoint_dir`` /
    ``checkpoint_every`` as in the source (every n steps; resumes if a checkpoint exists).
    """

    kc: int = 4
    regime: str = "dispersive"
    dt: float = 0.0125
    end_time: float = 10.0
    save_times: Sequence[float] = ()
    chem_volume_l: float = 10.0
    label: str = ""
    adaptivity: AdaptivitySettingsMomas | None = None
    uniform: UniformSettingsMomas = field(default_factory=UniformSettingsMomas)
    checkpoint_dir: str | Path | None = None
    checkpoint_every: int = 0


@runtime_checkable
class TransportBackendMomas(Protocol):
    """A transport backend that can also run the MoMaS family."""

    def run_momas(self, hooks: ChemistryHooksMomas, settings: RunSettingsMomas) -> RunResult: ...


def chemistry_hooks_momas_from_engine(
    model: Any,
    *,
    engine_class: Callable[..., Any] | None = None,
    reservoir_class: Callable[..., Any] | None = None,
) -> ChemistryHooksMomas:
    """Build hooks from the MoMaS model (``EasyModel``, or a path to ``spec.json``).

    Reproduces what ``adap.py`` / ``coupled.py`` do with the engine: ``EasyModel.read(spec.json)``; the cell
    engine is ``FastAnchorMomasPhreeqcRM(model, materials, representative_volume_l=..., concentration_scale=...,
    zero_tolerance=..., anchor_mode=...)`` (a ``MomasEasyPhreeqcRM`` with the cheaper, bit-identical site
    re-anchoring); the inlet is the mobile snapshot of a ``MomasEasyPhreeqcRM(model, ["inlet", "inlet"],
    concentration_scale=..., initial_totals=[injection_aqueous_total, leaching_aqueous_total])`` reservoir, closed
    immediately. ``engine_class`` / ``reservoir_class`` replace the two classes (tests, other engines).
    """

    if isinstance(model, (str, Path)):
        from asrtm_dg.engines.momas_model import EasyModel

        model = EasyModel.read(model)
    if engine_class is None:
        from asrtm_dg.engines.momas_fast import FastAnchorMomasPhreeqcRM

        engine_class = FastAnchorMomasPhreeqcRM
    if reservoir_class is None:
        from asrtm_dg.engines.momas import MomasEasyPhreeqcRM

        reservoir_class = MomasEasyPhreeqcRM

    def open_chemistry(
        materials: np.ndarray,
        representative_volume_l: np.ndarray,
        *,
        concentration_scale: float,
        zero_tolerance: float,
        anchor_mode: str,
    ) -> Any:
        return engine_class(
            model,
            materials,
            representative_volume_l=representative_volume_l,
            concentration_scale=concentration_scale,
            zero_tolerance=zero_tolerance,
            anchor_mode=anchor_mode,
        )

    def inlet_mobile(*, concentration_scale: float) -> np.ndarray:
        with reservoir_class(
            model,
            ["inlet", "inlet"],
            concentration_scale=concentration_scale,
            initial_totals=[
                model.chemistry["injection_aqueous_total"],
                model.chemistry["leaching_aqueous_total"],
            ],
        ) as reservoir:
            return reservoir.snapshot.mobile.copy()

    return ChemistryHooksMomas(spec=model.spec, open_chemistry=open_chemistry, inlet_mobile=inlet_mobile)


def run_reactive_transport_momas(
    settings: RunSettingsMomas,
    engine: Any,
    backend: str | TransportBackendMomas = "adaptdg",
) -> RunResult:
    """Run the MoMaS Easy 2D example (adaptive ADAP or uniform DG1).

    ``engine`` is the MoMaS model (``EasyModel`` or a path to ``spec.json``; hooks are built with
    :func:`chemistry_hooks_momas_from_engine`) or ready-made :class:`ChemistryHooksMomas`. ``backend`` is a
    registered name or a backend object with ``run_momas``. ``RunResult.raw`` is the dict ``{"geometry",
    "saved", "stats"}`` of the source drivers; ``RunResult.extra`` repeats those three keys.
    """

    hooks = (
        engine
        if isinstance(engine, ChemistryHooksMomas)
        else chemistry_hooks_momas_from_engine(engine)
    )
    transport = get_backend(backend) if isinstance(backend, str) else backend
    if not hasattr(transport, "run_momas"):
        raise TypeError(
            f"Transport backend {backend!r} does not support the MoMaS family (run_momas)"
        )
    return transport.run_momas(hooks, settings)

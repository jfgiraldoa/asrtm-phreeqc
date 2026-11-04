"""Glue between the asrtm-dg chemistry engines and interchangeable transport backends.

A *transport backend* owns the time loop and the mesh adaptation and calls back into the
chemistry through :class:`ChemistryHooks`. This module is neutral: it imports no transport code,
no dolfinx and no PhreeqcRM. Backends live in ``asrtm_dg.backends`` and register themselves
with :func:`register_backend`.

Why the backend owns the loop: the chemistry-aware marking needs the chemistry cell size
and the transport-to-chemistry transfer happens inside every step, so a plain "transport, then
react" split would change the numerics.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Protocol, Sequence, runtime_checkable

import numpy as np

# Trace floor applied to every transported component (as in the source driver,
# PHREEQC_MODEL_FLOOR_MOL_L of asrtm-phreeqc-public).
DEFAULT_MODEL_FLOOR_MOL_L = 1.0e-20


@dataclass(frozen=True)
class ChemistryHooks:
    """What a transport backend needs from the chemistry.

    ``snapshot()`` returns the current chemistry state (object with ``concentrations``: dict
    name -> flat array over chemistry cells, C order of the (ny, nx) grid).
    ``react(inputs, time_step)`` takes ``inputs`` (dict name -> (ny, nx) array), advances the
    engine and returns an object with ``concentrations`` (flat arrays).
    ``boundary`` is the inflow concentration per component.
    ``seed_fields(snapshot, shape)`` returns extra (ny, nx) fields (e.g. minerals) used only to
    seed the predictive mesh (None: no extra fields).
    ``solid_inventory(name, state, shape, areas)`` returns the solid inventory of a component
    for the mass diagnostics (None: zero).
    ``model_floor`` is the trace floor applied to every transported component [mol/L].
    """

    components: tuple[str, ...]
    snapshot: Callable[[], Any]
    react: Callable[..., Any]
    boundary: Mapping[str, float]
    seed_fields: Callable[[Any, tuple[int, int]], Mapping[str, np.ndarray]] | None = None
    solid_inventory: Callable[[str, Any, tuple[int, int], np.ndarray], float] | None = None
    model_floor: float = DEFAULT_MODEL_FLOOR_MOL_L


@dataclass(frozen=True)
class AdaptivitySettings:
    """Adaptivity parameters (Dorfler marking and refinement budget)."""

    theta: float
    epsilon_chem: float
    eligibility_factor: float
    tie_tolerance: float
    initial_cells_2d: tuple[int, int]
    maximum_refinements: int


@dataclass(frozen=True)
class RunSettings:
    """Neutral run description (mirror of ``adaptdg.loops.two_d.LoopSettings2D`` plus run options).

    ``steps`` is the configured number of physical steps; ``steps_to_run`` (None: all) runs
    fewer. ``transport_policy`` is backend specific (for adaptdg an
    ``adaptdg.loops.mesh_policy.ReactiveTransportPolicy2D``; None: restart the mesh at every step).
    The remaining options mirror the keyword arguments of the adaptdg loop: restart
    (``start_step``, ``chemistry_replay_inputs``, ``restart_*``), snapshots and callbacks.
    """

    lower: tuple[float, float]
    upper: tuple[float, float]
    chemistry_cells: tuple[int, int]
    time_step: float
    steps: int
    diffusion: float
    velocity: tuple[float, float]
    degree: int
    adaptivity: AdaptivitySettings
    negative_concentration_policy: str = "legacy_clip"
    time_scheme: str = "backward_euler"
    left_inlet_y_min: float | None = None
    top_inlet_x_max: float | None = None
    # run / mesh / restart options
    steps_to_run: int | None = None
    maximum_refinement_solves: int | None = None
    start_step: int = 0
    chemistry_replay_inputs: Sequence[Mapping[str, np.ndarray]] = ()
    snapshot_selection: Mapping[int, Sequence[int]] | None = None
    step_callback: Callable[[Any], None] | None = None
    retain_all_steps: bool = True
    progress: Callable[[Any], None] | None = None
    transport_policy: Any = None
    restart_transport_triangles: np.ndarray | None = None
    reaction_increment_history: bool = False
    restart_reaction_history: dict[str, np.ndarray] | None = None
    restart_older_reaction_history: dict[str, np.ndarray] | None = None
    # DG1 history at mesh rebuilds: "rebuild" (restart from chemistry-grid averages) or "f2a"
    # (history-preserving rebuild, ``adaptdg.transfer.f2a``); ``f2a_options`` is an ``adaptdg.transfer.f2a.F2AOptions``
    # (None: all three changes). ``fast`` selects the cost-only fast path (``adaptdg.loops.fastadap``).
    history_policy: str = "rebuild"
    f2a_options: Any = None
    fast: Any = False


@dataclass(frozen=True)
class RunResult:
    """Backend result passed through (``raw``) plus a small backend-independent summary."""

    backend: str
    raw: Any
    n_steps: int
    final_time: float | None = None
    extra: dict[str, Any] = field(default_factory=dict)


@runtime_checkable
class TransportBackend(Protocol):
    """A transport code that can drive the chemistry.

    The backend owns its time loop and mesh adaptation and calls the chemistry hooks
    (``hooks.snapshot`` / ``hooks.react``) itself.
    """

    def run(self, hooks: ChemistryHooks, settings: RunSettings) -> RunResult: ...


_REGISTRY: dict[str, Callable[[], TransportBackend]] = {}


def register_backend(name: str, factory: Callable[[], TransportBackend]) -> None:
    """Register a backend factory (called without arguments by :func:`get_backend`)."""

    if not callable(factory):
        raise TypeError("factory must be callable")
    _REGISTRY[name] = factory


def get_backend(name: str) -> TransportBackend:
    """Instantiate the backend registered under ``name``."""

    _load_builtin_backends()
    try:
        factory = _REGISTRY[name]
    except KeyError:
        raise KeyError(
            f"Unknown transport backend {name!r}; registered: {sorted(_REGISTRY)}"
        ) from None
    return factory()


def available_backends() -> tuple[str, ...]:
    """Names of the registered backends (the transport package itself may be missing)."""

    _load_builtin_backends()
    return tuple(sorted(_REGISTRY))


def _load_builtin_backends() -> None:
    # Importing the module only registers the factory; adaptdg is imported when it is used.
    import asrtm_dg.backends.adaptdg_backend  # noqa: F401


def _solid_component_inventory_calcite_dolomite(
    name: str, calcite: np.ndarray, dolomite: np.ndarray, areas: np.ndarray
) -> float:
    """Mineral component inventory on the PHREEQC mol/kgw reporting basis."""

    calcite_factor = 1.0 if name in {"Ca", "C"} else 0.0
    dolomite_factor = {"Ca": 1.0, "C": 2.0, "Mg": 1.0}.get(name, 0.0)
    equivalents = (
        calcite_factor * np.asarray(calcite, dtype=np.float64)
        + dolomite_factor * np.asarray(dolomite, dtype=np.float64)
    )
    return float(np.sum(equivalents * areas))


def chemistry_hooks_from_engine(
    engine: Any,
    *,
    components: Sequence[str] | None = None,
    model_floor: float = DEFAULT_MODEL_FLOOR_MOL_L,
) -> ChemistryHooks:
    """Build hooks from a 2D calcite-dolomite engine.

    Reproduces the chemistry touchpoints of the original driver
    (``run_calcite_dolomite_adaptive_2d``): ``chemistry.snapshot`` (a property),
    ``chemistry.react(inputs, time_step=...)`` (no unit conversion: the engine takes and
    returns mol/L water), ``chemistry.boundary``, the Calcite/Dolomite seed fields reshaped to
    the chemistry grid, and the mineral inventory on the mol/kgw basis.
    """

    if components is None:
        from asrtm_dg.engines.equilibrium_2d import COMPONENTS_2D

        components = COMPONENTS_2D
    components = tuple(components)

    def snapshot() -> Any:
        return engine.snapshot

    def react(inputs: Mapping[str, np.ndarray], time_step: float) -> Any:
        return engine.react(inputs, time_step=time_step)

    def seed_fields(state: Any, shape: tuple[int, int]) -> dict[str, np.ndarray]:
        return {
            "Calcite": state.calcite.reshape(shape),
            "Dolomite": state.dolomite.reshape(shape),
        }

    def solid_inventory(name: str, state: Any, shape: tuple[int, int], areas: np.ndarray) -> float:
        return _solid_component_inventory_calcite_dolomite(
            name, state.calcite.reshape(shape), state.dolomite.reshape(shape), areas
        )

    return ChemistryHooks(
        components=components,
        snapshot=snapshot,
        react=react,
        boundary={name: float(engine.boundary[name]) for name in components},
        seed_fields=seed_fields,
        solid_inventory=solid_inventory,
        model_floor=model_floor,
    )


def run_reactive_transport(
    settings: RunSettings,
    engine: Any,
    backend: str | TransportBackend = "adaptdg",
) -> RunResult:
    """Run a full reactive-transport simulation.

    ``engine`` is an asrtm-dg engine (hooks are built with
    :func:`chemistry_hooks_from_engine`) or ready-made :class:`ChemistryHooks`.
    ``backend`` is a registered name or a backend object.
    """

    hooks = engine if isinstance(engine, ChemistryHooks) else chemistry_hooks_from_engine(engine)
    transport = get_backend(backend) if isinstance(backend, str) else backend
    return transport.run(hooks, settings)

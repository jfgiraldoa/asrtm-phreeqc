"""1D glue (Engesgaard, cation exchange) between the asrtm-dg engines and a transport backend.

Neutral like :mod:`asrtm_dg.coupling`: no transport code, no dolfinx, no PhreeqcRM imports.
The 2D entry point (:func:`asrtm_dg.coupling.run_reactive_transport`) is untouched; the 1D family
has its own entry point :func:`run_reactive_transport_1d` because its settings, hooks and result
differ (one chemistry grid axis, a scalar velocity, no restart/snapshot machinery). The backend
registry is shared: a backend that supports 1D implements :meth:`TransportBackend1D.run_1d`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Protocol, Sequence, runtime_checkable

import numpy as np

from asrtm_dg.coupling import RunResult, get_backend


@dataclass(frozen=True)
class ChemistryHooks1D:
    """What a 1D transport backend needs from the chemistry.

    ``snapshot()`` returns the current chemistry state (object with ``concentrations``: dict
    name -> (chemistry_cells,) array). ``react(inputs, time_step)`` takes ``inputs`` (dict
    name -> (chemistry_cells,) array, mol/L water), advances the engine and returns an object with
    ``concentrations``. ``boundary`` is the inflow concentration per transported component.
    """

    components: tuple[str, ...]
    snapshot: Callable[[], Any]
    react: Callable[..., Any]
    boundary: Mapping[str, float]


@dataclass(frozen=True)
class AdaptivitySettings1D:
    """Neutral mirror of ``adaptdg.loops.one_d.Adap1DSettings`` (same names and defaults)."""

    theta: float = 0.3
    epsilon_chem: float = 0.1
    eligibility_factor: float = 0.24
    tie_tolerance: float = 0.35
    initial_cells: int = 4
    first_step_solves: int = 30
    step_solves: int = 3
    coarsen_tol: float = 1e-3
    coarsen_interval: int = 1
    penalty: float = 8.0
    positivity: str = "clip"  # "clip" (legacy_clip), "conservative" or "mixing"

    @classmethod
    def uniform(
        cls, cells: int, *, positivity: str = "mixing", penalty: float = 8.0
    ) -> "AdaptivitySettings1D":
        """Adaptivity off: fixed uniform mesh of ``cells`` cells, one solve per step, no
        coarsening (the configuration of the Engesgaard uniform-RM driver)."""

        return cls(
            initial_cells=cells, first_step_solves=1, step_solves=1, coarsen_tol=-1.0,
            penalty=penalty, positivity=positivity,
        )


@dataclass(frozen=True)
class RunSettings1D:
    """Neutral 1D run description (mirror of ``Adap1DRun`` arguments plus run options).

    Flow goes left to right with the inlet at ``lower``. ``steps`` physical steps of
    ``time_step`` are run (``steps_to_run`` < ``steps`` runs fewer). ``progress(k, n, info)`` is
    called after each step (``info`` = the dict returned by ``Adap1DRun.step``).
    """

    lower: float
    upper: float
    chemistry_cells: int
    time_step: float
    steps: int
    diffusion: float
    velocity: float
    adaptivity: AdaptivitySettings1D = field(default_factory=AdaptivitySettings1D)
    steps_to_run: int | None = None
    progress: Callable[[int, int, Any], None] | None = None


@runtime_checkable
class TransportBackend1D(Protocol):
    """A transport backend that can also run the 1D family."""

    def run_1d(self, hooks: ChemistryHooks1D, settings: RunSettings1D) -> RunResult: ...


def chemistry_hooks_1d_from_engine(
    engine: Any, *, components: Sequence[str] | None = None
) -> ChemistryHooks1D:
    """Build hooks from a 1D engine (``EngesgaardPhreeqcRM`` or ``CationExchangePhreeqcRM``).

    Reproduces what the source drivers do with the engine: ``engine.snapshot`` (property),
    ``engine.react(inputs, time_step=...)`` with no unit conversion (mol/L water in and out) and
    ``engine.boundary[c]`` for the component list of the engine (``TRANSPORTED_COMPONENTS`` for
    Engesgaard, ``EXCHANGE_COMPONENTS`` for cation exchange). Other engines need ``components``.
    """

    if components is None:
        from asrtm_dg.engines.engesgaard import TRANSPORTED_COMPONENTS, EngesgaardPhreeqcRM
        from asrtm_dg.engines.exchange import EXCHANGE_COMPONENTS, CationExchangePhreeqcRM

        if isinstance(engine, EngesgaardPhreeqcRM):
            components = TRANSPORTED_COMPONENTS
        elif isinstance(engine, CationExchangePhreeqcRM):
            components = EXCHANGE_COMPONENTS
        else:
            raise TypeError(
                "components must be given for engines other than EngesgaardPhreeqcRM and "
                "CationExchangePhreeqcRM"
            )
    components = tuple(components)

    def snapshot() -> Any:
        return engine.snapshot

    def react(inputs: Mapping[str, np.ndarray], time_step: float) -> Any:
        return engine.react(inputs, time_step=time_step)

    return ChemistryHooks1D(
        components=components,
        snapshot=snapshot,
        react=react,
        boundary={name: float(engine.boundary[name]) for name in components},
    )


def run_reactive_transport_1d(
    settings: RunSettings1D,
    engine: Any,
    backend: str | TransportBackend1D = "adaptdg",
) -> RunResult:
    """Run a 1D reactive-transport simulation (Engesgaard or cation exchange).

    ``engine`` is a 1D asrtm-dg engine or ready-made :class:`ChemistryHooks1D`; ``backend`` is a
    registered name or a backend object with ``run_1d``. ``RunResult.raw`` is the backend run
    object; ``RunResult.extra`` carries ``cells`` (transport cells per step), ``last_chemistry``
    (object returned by the last ``react``), ``chemistry_centres`` and ``edges`` (last solved
    transport mesh).
    """

    hooks = (
        engine if isinstance(engine, ChemistryHooks1D) else chemistry_hooks_1d_from_engine(engine)
    )
    transport = get_backend(backend) if isinstance(backend, str) else backend
    if not hasattr(transport, "run_1d"):
        raise TypeError(f"Transport backend {backend!r} does not support the 1D family (run_1d)")
    return transport.run_1d(hooks, settings)

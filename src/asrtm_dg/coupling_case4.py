"""Case 4 (evolving porosity, Xie B2) glue between the asrtm-dg chemistry (``Case4Chemistry``) and a transport backend.

Neutral like :mod:`asrtm_dg.coupling`: no transport code, no dolfinx, no PhreeqcRM imports at module level.
The 2D calcite-dolomite, 1D and MoMaS entry points are untouched; Case 4 has its own entry point
:func:`run_reactive_transport_case4`.

Source: ``methods/case4dev/run_case4_dg.py::main`` (asrtm-phreeqc-public @ a152b91). The glue is a THIN STEP LOOP
(:func:`run_step_loop`): it reproduces only the numerical loop of that driver, in the same order (dt rule, output-time
shortening, ``advance_case4_step``, recording of the same per-step records and diagnostics), and nothing else: no
SQLite history, no flock, no code-hash bookkeeping, no checkpoint/resume, no CLI. Per-step rows are returned in memory
(and optionally handed to ``settings.step_callback``); persisting them is the caller's job.

The transport object (``HistoryDGTransport``, ``FVUpwindTransport``, ``FastPersistentAdaptiveTransport`` ...) and
``advance_case4_step`` come from the backend (for adaptdg: ``adaptdg.case4``); the loop only uses the duck-typed
attributes the driver uses (``step``, ``substep_log``, ``solver.nodal`` / ``nodal`` + ``mesh.edges()`` /
``time.current``, ``set_substep_dt`` or ``dt``, ``bdf2_offset``/``bdf2_startup``).
"""

from __future__ import annotations

import math
import time
from dataclasses import dataclass
from types import SimpleNamespace
from typing import Any, Callable, Protocol, Sequence, runtime_checkable

import numpy as np

from asrtm_dg.coupling import RunResult, get_backend

YEAR_S = 365.25 * 86400.0
# Element totals with a mineral partner (C, Ca, S) or conservative (Na).
ELEMENTS = ("C", "Ca", "S", "Na")

TRANSPORTS = ("dg", "adap", "adap_fast", "uniform_fine", "adap_asfem")
TIME_SCHEMES = ("be", "bdf2")
HISTORIES = ("mean", "dg1", "fv0")
POSITIVITIES = ("none", "local", "local_minmod", "local_minmod_chem", "local_fct")
REACTION_UPDATES = ("additive", "proportional")
ADAP_POSITIVITIES = ("global_projection", "local")
DT_RULES = ("fixed", "courant")
GEOMETRY_UPDATES = ("after_transport", "reaction_midpoint")
ASFEM_NORMS = ("paper", "case4", "paper_ccap")


@dataclass(frozen=True)
class RunSettingsCase4:
    """Neutral Case 4 run description (mirror of the options of ``run_case4_dg.py``, same defaults).

    Exactly one of ``years`` (horizon in years of 365.25 d) or ``steps`` must be given. ``output_years`` (a
    sequence of times in years) shortens steps to land on them (and on the horizon). The driver's ``--case b1``
    (needs the unextracted ``chemistry_b1`` engine), ``--resume``, ``--stop-after-steps``, ``--progress-every``,
    ``--output-dir`` and ``--repo`` have no counterpart (see docs/DESIGN.md). ``progress(step, total, row)`` is
    called after every step (``total`` is None with a variable dt); ``step_callback(row)`` receives every row
    (also row 0); ``retain_rows=False`` keeps only the last row in memory.
    """

    cells: int = 80
    transport: str = "dg"
    time_scheme: str | None = None
    history: str = "dg1"
    positivity: str = "local"
    transport_cells: int | None = None
    reaction_update: str = "additive"
    tvb_m: float = 0.0
    adap_positivity: str = "global_projection"
    years: float | None = None
    steps: int | None = None
    step_s: float = 21600.0
    dt_rule: str = "fixed"
    dt_max: float | None = None
    dt_growth: float = 1.5
    output_years: Sequence[float] | None = None
    substeps: int = 6
    geometry_update: str = "after_transport"
    clog_porosity: float | None = None
    adap_max_level: int = 3
    adap_theta: float = 0.5
    adap_max_solves: int = 2
    adap_coarsen_tolerance: float = 1e-3
    asfem_tolerance: float = 1e-2
    asfem_norm: str = "paper"
    asfem_max_solves: int = 6
    asfem_resolution: float | None = None
    asfem_bounds: float | None = None
    progress: Callable[[int, int | None, dict], None] | None = None
    step_callback: Callable[[dict], None] | None = None
    retain_rows: bool = True

    def __post_init__(self) -> None:
        # The checks of ``run_case4_dg.py::main`` that do not depend on the transport classes.
        for name, choices in (
            ("transport", TRANSPORTS), ("history", HISTORIES), ("positivity", POSITIVITIES),
            ("reaction_update", REACTION_UPDATES), ("adap_positivity", ADAP_POSITIVITIES),
            ("dt_rule", DT_RULES), ("geometry_update", GEOMETRY_UPDATES), ("asfem_norm", ASFEM_NORMS),
        ):
            if getattr(self, name) not in choices:
                raise ValueError(f"{name} must be one of {choices}, got {getattr(self, name)!r}")
        if self.time_scheme is not None and self.time_scheme not in TIME_SCHEMES:
            raise ValueError(f"time_scheme must be None or one of {TIME_SCHEMES}")
        if self.positivity in ("local_minmod_chem", "local_fct") and self.transport != "adap_fast":
            raise ValueError("positivity local_minmod_chem / local_fct need transport adap_fast")
        if (self.years is None) == (self.steps is None):
            raise ValueError("give exactly one of years or steps")
        if self.dt_rule == "courant":
            if self.years is None or self.dt_max is None:
                raise ValueError("dt_rule courant needs years and dt_max")
            if self.dt_max < self.step_s or self.dt_growth < 1.0:
                raise ValueError("need dt_max >= step_s and dt_growth >= 1")
        elif self.dt_max is not None:
            raise ValueError("dt_max applies to dt_rule courant")
        if self.varying and (self.transport not in ("dg", "adap_fast", "uniform_fine")
                             or self.time_scheme is not None):
            raise ValueError("dt_rule courant / output_years apply to transport dg, adap_fast or "
                             "uniform_fine (no time_scheme)")
        if self.time_scheme is not None:
            if self.transport not in ("dg", "adap_fast", "adap_asfem"):
                raise ValueError("time_scheme applies to transport dg, adap_fast or adap_asfem")
            if self.transport == "dg" and (self.history, self.positivity) != ("dg1", "local"):
                raise ValueError("time_scheme with dg requires history dg1 and positivity local")
        if self.output_years is not None:
            if any(v <= 0 or v * YEAR_S > self.horizon_s * (1 + 1e-12) for v in self.output_years):
                raise ValueError("output_years must lie in (0, horizon]")
        if (self.steps is not None and self.steps < 1) or self.horizon_s <= 0 or self.cells < 2 \
                or self.substeps < 2 or self.substeps % 2 or self.step_s <= 0:
            raise ValueError(
                "need steps >= 1, cells >= 2, an even number of substeps >= 2 and step_s > 0")

    @property
    def varying(self) -> bool:
        """Variable macro step (courant rule or output times), as ``varying`` in the driver."""
        return self.dt_rule == "courant" or self.output_years is not None

    @property
    def adaptive(self) -> bool:
        return self.transport in ("adap", "adap_fast", "uniform_fine", "adap_asfem")

    @property
    def horizon_s(self) -> float:
        return self.years * YEAR_S if self.years is not None else self.steps * self.step_s

    @property
    def total_steps(self) -> int | None:
        """Number of macro steps (None when the dt varies: not known in advance)."""
        if self.varying:
            return None
        return self.steps if self.steps is not None else math.ceil(
            self.years * YEAR_S / self.step_s - 1e-9)

    @property
    def target_times_s(self) -> list[float]:
        """Output targets plus the horizon, as ``targets_s`` in the driver (empty if the dt is fixed)."""
        if not self.varying:
            return []
        outputs = [float(v) for v in self.output_years] if self.output_years else []
        return sorted({v * YEAR_S for v in outputs if v * YEAR_S < self.horizon_s} | {self.horizon_s})


@dataclass(frozen=True)
class ChemistryHooksCase4:
    """What a Case 4 transport backend needs from the chemistry and the Case 4 model.

    ``chemistry``: the engine (``Case4Chemistry``-like: ``cells``, ``components``, ``component_index``,
    ``inlet``, ``concentrations``, ``minerals_mol``, ``react(concentrations, porosity, minerals_mol_per_reactor,
    time_s, dt_s) -> (aqueous, minerals, balance)``). It is stateful (PhreeqcRM): use a fresh one per run.
    ``model``: namespace with ``VM_M3_MOL``, ``darcy_flux_m_s``, ``ReactorVolumeBasis``, ``evolve_porosity``
    (the ``Case4Model`` of ``adaptdg.case4.coupling``). ``length_m``: column length. ``install_clog_threshold(phi_min)``
    sets the benchmark-style clogging rule on the engine (None: not available).
    """

    chemistry: Any
    model: Any
    length_m: float
    install_clog_threshold: Callable[[float], None] | None = None


@runtime_checkable
class TransportBackendCase4(Protocol):
    """A transport backend that can also run Case 4."""

    def run_case4(self, hooks: ChemistryHooksCase4, settings: RunSettingsCase4) -> RunResult: ...


# --------------------------------------------------------------- instrumentation
class TimedChemistry:
    """Proxy: times chemistry and adds the Na balance (no mineral partner).

    Verbatim ``TimedChemistry`` of ``run_case4_dg.py``. The Na balance and ``time_override_s`` (variable-dt mode:
    exact midpoint time of the step) enter the numerics/records, so they are part of the loop, not diagnostics only.
    """

    def __init__(self, chemistry):
        self._chem, self.seconds = chemistry, 0.0
        self.time_override_s = None

    def __getattr__(self, name):
        return getattr(self._chem, name)

    def react(self, concentrations, porosity, minerals, time_s, dt_s):
        t0 = time.perf_counter()
        if self.time_override_s is not None:
            time_s = self.time_override_s
        aqueous, minerals_after, balance = self._chem.react(
            concentrations, porosity, minerals, time_s, dt_s)
        self.seconds += time.perf_counter() - t0
        balance = dict(balance)
        na = self._chem.component_index.get("Na")
        if na is not None:  # B1 has no Na: the balance is simply absent
            before, after = concentrations[na] * porosity, aqueous[na] * porosity
            balance["Na"] = {"absolute_mol_per_reactor": np.abs(after - before),
                             "relative": np.abs(after - before) / np.maximum(np.abs(before), 1e-30)}
        return aqueous, minerals_after, balance


class TimedTransport:
    def __init__(self, transport):
        self._t, self.seconds = transport, 0.0

    def __getattr__(self, name):
        return getattr(self._t, name)

    def step(self, state, flux):
        t0 = time.perf_counter()
        result = self._t.step(state, flux)
        self.seconds += time.perf_counter() - t0
        return result


def inventories(state, chemistry, widths):
    """Element inventories in mol per m2 of column cross-section (verbatim from the driver)."""
    ix = chemistry.component_index
    aq = 1000.0 * state.porosity * widths
    bulk = 1000.0 * widths
    c = state.concentrations_mol_l
    cal = state.minerals_mol_per_reactor["Calcite"]
    gyp = state.minerals_mol_per_reactor["Gypsum"]
    out = {"C": float(aq @ c[ix["C"]] + bulk @ cal),
           "Ca": float(aq @ c[ix["Ca"]] + bulk @ (cal + gyp)),
           "S": float(aq @ c[ix["S"]] + bulk @ gyp)}
    if "Na" in ix:
        out["Na"] = float(aq @ c[ix["Na"]])
    return out


def install_clog_threshold(chem, phi_min, minimal_area=1.0e-6):
    """Benchmark-style clogging (Pavuluri et al. 2022, Case 4); verbatim ``_install_clog_threshold`` of the driver.

    Once a reactor's porosity reaches ``phi_min`` the reactive areas of calcite and gypsum are set to a minimal value,
    which stops further mineral change in that reactor. Otherwise the areas are the engine's (calcite
    0.1 (vf/vf0)^0.667, gypsum 0.1).
    """
    from asrtm_dg.engines.case4 import INITIAL_CALCITE_VF, VM_M3_MOL, _check

    def set_area(porosity, minerals_mol):
        calcite_vf = minerals_mol["Calcite"] * VM_M3_MOL["Calcite"] * 1e3
        area_calcite = 0.1 * np.power(calcite_vf / INITIAL_CALCITE_VF, 0.667)
        area_gypsum = np.full(chem.cells, 0.1)
        clogged = np.asarray(porosity) <= phi_min
        area_calcite[clogged] = minimal_area
        area_gypsum[clogged] = minimal_area
        lines = []
        for i in range(chem.cells):
            lines.append(f"KINETICS_MODIFY {i}\n -component Calcite\n -d_params {area_calcite[i]:.17g} 0\nEND\n"
                         f"KINETICS_MODIFY {i}\n -component Gypsum\n -d_params {area_gypsum[i]:.17g} 0\nEND\n")
        _check(chem.rm, chem.rm.RunString(True, True, True, "\n".join(lines) + "END\n"),
               "update Case 4 surface-area parameters")
    chem._set_kinetic_area = set_area


def chemistry_hooks_case4_from_engine(engine: Any = None, *, cells: int = 80) -> ChemistryHooksCase4:
    """Build hooks from a Case 4 engine (None: a new ``Case4Chemistry(cells)``).

    The model namespace is asrtm-dg's own (``engines.case4`` constants and ``geometry``). Note that
    ``Case4Chemistry`` maps cell i to resident SOLUTION i+1 (2..80 cells); for N > 80 pass an engine built by the
    caller (the driver's ``chemistry_n.make_chemistry(cells, "single")`` is not part of asrtm-dg).
    """
    from asrtm_dg.engines import case4 as case4_module
    from asrtm_dg.geometry import ReactorVolumeBasis, evolve_porosity

    if engine is None:
        engine = case4_module.Case4Chemistry(cells)
    model = SimpleNamespace(
        VM_M3_MOL=case4_module.VM_M3_MOL,
        darcy_flux_m_s=case4_module.darcy_flux_m_s,
        ReactorVolumeBasis=ReactorVolumeBasis,
        evolve_porosity=evolve_porosity,
    )
    return ChemistryHooksCase4(
        chemistry=engine, model=model, length_m=case4_module.LENGTH_M,
        install_clog_threshold=lambda phi_min: install_clog_threshold(engine, phi_min),
    )


# ------------------------------------------------------------------- thin loop
def run_step_loop(
    hooks: ChemistryHooksCase4,
    settings: RunSettingsCase4,
    transport: Any,
    *,
    advance: Callable[..., tuple[Any, dict]],
    initial_state: Callable[[Any], Any],
    next_dt: Callable[..., tuple[float, float, float | None]] | None,
    backend_name: str,
) -> RunResult:
    """The numerical loop of ``run_case4_dg.py::main`` (no I/O, no resume).

    ``transport`` is the raw transport object (the driver's ``backend``); ``advance(chemistry, state, transport,
    step=, time_step_s=, strang_substeps=, geometry_update=)`` is ``advance_case4_step`` bound to the model;
    ``initial_state(chemistry)`` is ``Case4State.initial``; ``next_dt`` is ``variable_dt.next_dt`` (needed when
    ``settings.varying``). ``RunResult.raw`` is ``{"rows", "components", "edges_m", "summary"}``: ``rows`` holds,
    per step (row 0 = initial state), what the driver writes to its history rows: ``step``, ``time_s``,
    ``darcy_flux_m_s``, ``record`` and the arrays ``porosity``, ``concentrations``, ``calcite_mol``, ``gypsum_mol``,
    ``nodal``, ``boundary_net_mol_m2``, ``outlet_mol_l``, ``transport_edges`` (None where the driver stores NULL).
    """
    s = settings
    raw_chem = hooks.chemistry
    chemistry = TimedChemistry(raw_chem)
    timed = TimedTransport(transport)
    backend = transport
    varying, adaptive = s.varying, s.adaptive
    tb = s.time_scheme is not None
    steps, horizon_s, targets_s = s.total_steps, s.horizon_s, s.target_times_s
    widths = np.diff(np.linspace(0.0, hooks.length_m, s.cells + 1))
    components = list(raw_chem.components)
    nc = len(components)
    elements = tuple(e for e in ELEMENTS if e in components)

    state = initial_state(raw_chem)
    initial_inventory = inventories(state, raw_chem, widths)
    q0, t_now_s, dt_nominal_prev = hooks.model.darcy_flux_m_s(state.porosity), 0.0, s.step_s
    rows: list[dict] = []

    def emit(row):
        if s.retain_rows:
            rows.append(row)
        else:
            rows[:] = [row]
        if s.step_callback is not None:
            s.step_callback(row)

    emit({"step": 0, "time_s": 0.0, "darcy_flux_m_s": q0,
          "record": {"inventory_mol_m2": initial_inventory, "dt_s": 0.0},
          "porosity": state.porosity.copy(), "concentrations": state.concentrations_mol_l.copy(),
          "calcite_mol": state.minerals_mol_per_reactor["Calcite"].copy(),
          "gypsum_mol": state.minerals_mol_per_reactor["Gypsum"].copy(),
          "nodal": (np.repeat(state.concentrations_mol_l[:, :, None], 2, axis=2)
                    if s.history == "dg1" and not adaptive else None),
          "boundary_net_mol_m2": None, "outlet_mol_l": None, "transport_edges": None})
    boundary_total = np.zeros(nc)

    stop = math.inf if varying else steps
    ix = {e: components.index(e) for e in elements}
    worst = {"cumulative_relative_defect": {e: 0.0 for e in elements},
             "reaction_max_abs_mol_per_reactor": {e: 0.0 for e in elements},
             "transport_max_relative": 0.0, "cells_fixed": 0, "cells_scaled": 0,
             "min_mean_raw": {e: math.inf for e in elements}}
    t_loop = time.perf_counter()
    step, landed_horizon = 0, False
    while step < stop and not landed_horizon:
        step += 1
        timed.seconds = chemistry.seconds = 0.0
        if varying:
            dt_step, dt_nominal_prev, landed = next_dt(
                s.dt_rule, t_now_s, dt_nominal_prev, hooks.model.darcy_flux_m_s(state.porosity), q0,
                s.step_s, s.dt_max, s.dt_growth, targets_s)
            t_new_s = landed if landed is not None else t_now_s + dt_step
            landed_horizon = landed == horizon_s
            if adaptive:  # adap_fast / uniform_fine read self.dt at every solve (cache keyed on it)
                backend.dt = dt_step / s.substeps
            else:
                backend.set_substep_dt(dt_step / s.substeps)
            chemistry.time_override_s = t_now_s + 0.5 * dt_step
        else:
            dt_step, t_new_s = s.step_s, step * s.step_s
        t_now_s = t_new_s
        state, record = advance(chemistry, state, timed, step=step, time_step_s=dt_step,
                                strang_substeps=s.substeps, geometry_update=s.geometry_update)
        record.update(time_s=t_new_s, dt_s=dt_step)
        if s.transport_cells:
            record["transport_cells"] = int(s.transport_cells)
            record["min_prolonged_concentration"] = float(backend.min_prolonged)
            record["min_prolonged_by_component"] = {k: float(v) for k, v in backend.min_by_component.items()}
        if varying:
            record["dt_nominal_s"] = dt_nominal_prev
        log = list(backend.substep_log)
        backend.substep_log.clear()
        if len(log) != s.substeps:
            raise RuntimeError("unexpected number of transport substep records")
        boundary = np.array([sum(e["balance"][n]["net_boundary_moles_per_m2"] for e in log)
                             for n in components])
        outlet = np.array([[e["balance"][n]["outlet_concentration_mol_l"] for n in components]
                           for e in log])
        boundary_total = boundary_total + boundary
        inv = inventories(state, raw_chem, widths)
        cumulative = {}
        for e in elements:
            defect = inv[e] - initial_inventory[e] - boundary_total[ix[e]]
            if tb:
                # BDF2 conserves J = I + (I^n - I^(n-1))/2 (zero for BE).
                defect += float(backend.bdf2_offset(state.porosity)[ix[e]]
                                - backend.bdf2_startup()[ix[e]])
            scale = max(abs(initial_inventory[e]), abs(boundary_total[ix[e]]), 1e-30)
            cumulative[e] = {"absolute_mol_m2": defect, "relative": abs(defect) / scale}
        pos = {n: {"min_mean_raw": min(x["positivity"][n]["min_mean_raw"] for x in log),
                   "max_mean_correction_mol_l": max(x["positivity"][n]["max_mean_correction_mol_l"] for x in log),
                   "moved_inventory_mol_m2": sum(x["positivity"][n]["moved_inventory_mol_m2"] for x in log),
                   "cells_fixed": sum(x["positivity"][n]["cells_fixed"] for x in log),
                   "cells_scaled": sum(x["positivity"][n]["cells_scaled"] for x in log)}
               for n in components}
        if "Na" not in components:
            record["absent_elements"] = ["Na"]
        record.pop("last_substep_transport_balance", None)
        record.update({"inventory_mol_m2": inv, "cumulative_balance": cumulative,
                       "positivity": pos, "seconds": {
                           "transport": timed.seconds, "chemistry": chemistry.seconds}})
        if adaptive:
            nodal, edges_t = backend.nodal, backend.mesh.edges()
            record.update(transport_cells=int(edges_t.size - 1),
                          adaptive={"max_cells": max(e["transport_cells"] for e in log),
                                    "solves": sum(e["solves"] for e in log),
                                    "merged": sum(e["merged"] for e in log),
                                    "max_level": max(e["max_level"] for e in log)})
            if "stopped_by" in log[0]:
                stops = [e["stopped_by"] for e in log]
                record["adaptive"]["stopped_by"] = {k: stops.count(k) for k in set(stops)}
                record["adaptive"]["max_relative_estimator"] = {
                    n: max(e["relative_estimators"][n] for e in log) for n in log[0]["relative_estimators"]}
        elif tb:
            nodal, edges_t = backend.time.current, None
        else:
            nodal = backend.solver.nodal if s.history == "dg1" else None
            edges_t = None
        row = {"step": step, "time_s": t_new_s, "darcy_flux_m_s": record["darcy_flux_m_s"], "record": record,
               "porosity": state.porosity.copy(), "concentrations": state.concentrations_mol_l.copy(),
               "calcite_mol": state.minerals_mol_per_reactor["Calcite"].copy(),
               "gypsum_mol": state.minerals_mol_per_reactor["Gypsum"].copy(),
               "nodal": None if nodal is None else np.array(nodal, copy=True),
               "boundary_net_mol_m2": boundary, "outlet_mol_l": outlet,
               "transport_edges": None if edges_t is None else np.array(edges_t, copy=True)}
        emit(row)

        for e in elements:
            worst["cumulative_relative_defect"][e] = max(worst["cumulative_relative_defect"][e],
                                                         cumulative[e]["relative"])
            worst["reaction_max_abs_mol_per_reactor"][e] = max(
                worst["reaction_max_abs_mol_per_reactor"][e],
                record["reaction_element_balance_max_absolute_mol_per_reactor"][e])
            worst["min_mean_raw"][e] = min(worst["min_mean_raw"][e], pos[e]["min_mean_raw"])
        worst["transport_max_relative"] = max(worst["transport_max_relative"],
                                              max(record["transport_component_balance_max_relative"].values()))
        worst["cells_fixed"] += sum(v["cells_fixed"] for v in pos.values())
        worst["cells_scaled"] += sum(v["cells_scaled"] for v in pos.values())
        if s.progress is not None:
            s.progress(step, steps, row)

    vm = hooks.model.VM_M3_MOL
    summary = {
        "completed_steps": step, "total_steps": steps,
        "finished": landed_horizon if varying else step == steps,
        "loop_seconds": time.perf_counter() - t_loop,
        "worst": worst, "final_time_s": t_now_s,
        "final_porosity_min": float(state.porosity.min()),
        "final_gypsum_vf_max": float((state.minerals_mol_per_reactor["Gypsum"] * vm["Gypsum"] * 1000.0).max()),
    }
    raw = {"rows": rows, "components": components,
           "edges_m": np.linspace(0.0, hooks.length_m, s.cells + 1), "summary": summary}
    return RunResult(backend=backend_name, raw=raw, n_steps=step, final_time=t_now_s,
                     extra={**raw, "state": state})


def run_reactive_transport_case4(
    settings: RunSettingsCase4,
    engine: Any = None,
    backend: str | TransportBackendCase4 = "adaptdg",
) -> RunResult:
    """Run the Case 4 example (evolving porosity, Xie B2) with the thin step loop.

    ``engine`` is a Case 4 engine (``Case4Chemistry``; None: a new ``Case4Chemistry(settings.cells)``) or ready-made
    :class:`ChemistryHooksCase4`. It is consumed by the run (PhreeqcRM state): pass a fresh one for every run.
    ``backend`` is a registered name or a backend object with ``run_case4``. ``RunResult.raw`` /
    ``RunResult.extra`` are described in :func:`run_step_loop`.
    """

    if isinstance(engine, ChemistryHooksCase4):
        hooks = engine
    else:
        hooks = chemistry_hooks_case4_from_engine(engine, cells=settings.cells)
    if hooks.chemistry.cells != settings.cells:
        raise ValueError(
            f"engine has {hooks.chemistry.cells} cells but settings.cells = {settings.cells}")
    transport = get_backend(backend) if isinstance(backend, str) else backend
    if not hasattr(transport, "run_case4"):
        raise TypeError(
            f"Transport backend {backend!r} does not support the Case 4 family (run_case4)"
        )
    return transport.run_case4(hooks, settings)

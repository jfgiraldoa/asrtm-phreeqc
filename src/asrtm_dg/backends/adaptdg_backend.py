"""Backend running the adaptdg adaptive 2D loop (optional dependency, imported lazily).

``import asrtm_dg.backends.adaptdg_backend`` only registers the factory; adaptdg (and
through it dolfinx) is imported when the backend is instantiated.
"""

from __future__ import annotations

import numpy as np

from asrtm_dg.coupling import ChemistryHooks, RunResult, RunSettings, register_backend
from asrtm_dg.coupling_1d import ChemistryHooks1D, RunSettings1D
from asrtm_dg.coupling_momas import ChemistryHooksMomas, RunSettingsMomas

_MISSING = (
    "The 'adaptdg' transport backend needs the optional package adaptdg. Install the extra "
    "with: pip install \"git+https://github.com/jfgiraldoa/adaptdg.git\" "
    "(extra 'adaptdg' of asrtm-dg; it also needs dolfinx from conda-forge)."
)


def _import_adaptdg_loop():
    try:
        import adaptdg.loop as loop
    except ImportError as exc:
        raise ImportError(_MISSING) from exc
    return loop


def _import_adaptdg_loop_1d():
    try:
        import adaptdg.loop_1d as loop_1d
    except ImportError as exc:
        raise ImportError(_MISSING) from exc
    return loop_1d


def _import_adaptdg_momas():
    try:
        import adaptdg.coupled_momas as coupled_momas
        import adaptdg.flow as flow
        import adaptdg.loop_momas as loop_momas
    except ImportError as exc:
        raise ImportError(_MISSING) from exc
    return loop_momas, coupled_momas, flow


class _Chemistry1DAdapter:
    """The duck-typed chemistry object of ``adaptdg.loop_1d.Chemistry1D`` over neutral hooks.

    Records the object returned by the last ``react`` (what the source drivers do by patching
    ``chemistry.react``)."""

    def __init__(self, hooks: ChemistryHooks1D) -> None:
        self._hooks = hooks
        self.boundary = dict(hooks.boundary)
        self.last = None

    @property
    def snapshot(self):
        return self._hooks.snapshot()

    def react(self, inputs, *, time_step):
        self.last = self._hooks.react(inputs, time_step)
        return self.last


class AdaptdgBackend:
    """Converts the neutral hooks/settings into adaptdg's loop types and runs the loop."""

    name = "adaptdg"

    def __init__(self) -> None:
        self._loop = _import_adaptdg_loop()

    def run(self, hooks: ChemistryHooks, settings: RunSettings) -> RunResult:
        loop = self._loop
        callbacks = loop.ChemistryCallbacks2D(
            snapshot=hooks.snapshot,
            react=hooks.react,
            boundary=hooks.boundary,
            seed_fields=hooks.seed_fields,
            solid_inventory=hooks.solid_inventory,
        )
        loop_settings = loop.LoopSettings2D(
            lower=settings.lower,
            upper=settings.upper,
            chemistry_cells=settings.chemistry_cells,
            time_step=settings.time_step,
            steps=settings.steps,
            diffusion=settings.diffusion,
            velocity=settings.velocity,
            degree=settings.degree,
            adaptivity=settings.adaptivity,
            negative_concentration_policy=settings.negative_concentration_policy,
            time_scheme=settings.time_scheme,
            left_inlet_y_min=settings.left_inlet_y_min,
            top_inlet_x_max=settings.top_inlet_x_max,
        )
        run = loop.run_adaptive_loop_2d(
            loop_settings,
            callbacks,
            components=hooks.components,
            model_floor=hooks.model_floor,
            steps=settings.steps_to_run,
            maximum_refinement_solves=settings.maximum_refinement_solves,
            start_step=settings.start_step,
            chemistry_replay_inputs=settings.chemistry_replay_inputs,
            snapshot_selection=settings.snapshot_selection,
            step_callback=settings.step_callback,
            retain_all_steps=settings.retain_all_steps,
            progress=settings.progress,
            transport_policy=settings.transport_policy,
            restart_transport_triangles=settings.restart_transport_triangles,
            reaction_increment_history=settings.reaction_increment_history,
            restart_reaction_history=settings.restart_reaction_history,
            restart_older_reaction_history=settings.restart_older_reaction_history,
        )
        steps = run.steps
        return RunResult(
            backend=self.name,
            raw=run,
            n_steps=len(steps),
            final_time=float(steps[-1].time) if steps else None,
        )

    def run_1d(self, hooks: ChemistryHooks1D, settings: RunSettings1D) -> RunResult:
        """Run ``adaptdg.loop_1d.Adap1DRun`` (1D family; needs no dolfinx)."""

        loop_1d = _import_adaptdg_loop_1d()
        a = settings.adaptivity
        chemistry = _Chemistry1DAdapter(hooks)
        run = loop_1d.Adap1DRun(
            chemistry, hooks.components, settings.lower, settings.upper,
            settings.chemistry_cells, settings.time_step, settings.diffusion, settings.velocity,
            loop_1d.Adap1DSettings(
                theta=a.theta, epsilon_chem=a.epsilon_chem,
                eligibility_factor=a.eligibility_factor, tie_tolerance=a.tie_tolerance,
                initial_cells=a.initial_cells, first_step_solves=a.first_step_solves,
                step_solves=a.step_solves, coarsen_tol=a.coarsen_tol,
                coarsen_interval=a.coarsen_interval, penalty=a.penalty, positivity=a.positivity,
            ),
        )
        n = settings.steps if settings.steps_to_run is None else settings.steps_to_run
        cells = []
        for k in range(n):
            info = run.step()
            cells.append(info["cells"])
            if settings.progress is not None:
                settings.progress(k + 1, n, info)
        return RunResult(
            backend=self.name,
            raw=run,
            n_steps=n,
            final_time=n * settings.time_step,
            extra={
                "cells": cells,
                "last_chemistry": chemistry.last,
                "chemistry_centres": 0.5 * (run.chem_edges[:-1] + run.chem_edges[1:]),
                "edges": run.last["edges_solved"] if n else None,
            },
        )

    def run_momas(self, hooks: ChemistryHooksMomas, settings: RunSettingsMomas) -> RunResult:
        """MoMaS Easy 2D: ADAP (``adaptdg.loop_momas.run``) or uniform DG1 (``coupled_momas.run_coupled``).

        The uniform branch repeats what ``methods/momas2d/run_momas2d.py`` does around ``run_coupled``."""

        loop_momas, coupled_momas, flow_module = _import_adaptdg_momas()
        a = settings.adaptivity
        if a is not None:
            raw = loop_momas.run(
                settings.kc, settings.regime, settings.dt, settings.end_time, settings.save_times,
                solves=a.solves, theta=a.theta, eligibility_factor=a.eligibility_factor,
                epsilon_chem=a.epsilon_chem, tie_tolerance=a.tie_tolerance, vms=a.vms,
                chem_volume_l=settings.chem_volume_l, label=settings.label, history=a.history,
                rebuild_every=a.rebuild_every, kb=a.kb, remap=a.remap, marking=a.marking,
                norm_phi=a.norm_phi, cap_before=a.cap_before, sing_radius=a.sing_radius,
                sing_min_size=a.sing_min_size, checkpoint_dir=settings.checkpoint_dir,
                checkpoint_every=settings.checkpoint_every, chemistry=hooks,
            )
        else:
            u = settings.uniform
            flow = flow_module.solve_momas_darcy(settings.kc)
            domain = flow.q.function_space.mesh
            materials = np.where(flow.info["material_tags"] == 1, "B", "A")
            h = 0.1 / settings.kc
            groups = (
                coupled_momas.square_groups(domain, h, h, 10 * settings.kc)
                if u.chem == "square" else None
            )
            saves = sorted(set(list(settings.save_times) + [settings.end_time]))
            raw = coupled_momas.run_coupled(
                domain, flow.facet_tags, (flow_module.INLET1, flow_module.INLET2), flow.q, materials,
                regime=settings.regime, dt=settings.dt, end_time=settings.end_time, groups=groups,
                save_times=saves, label=settings.label, penalty=u.penalty,
                chem_volume_l=settings.chem_volume_l, anchor_mode=u.anchor_mode,
                checkpoint_dir=settings.checkpoint_dir, checkpoint_every=settings.checkpoint_every,
                history=u.history, concentration_scale=u.concentration_scale,
                zero_tolerance=u.zero_tolerance, chemistry=hooks,
            )
        return RunResult(
            backend=self.name,
            raw=raw,
            n_steps=int(raw["stats"]["steps"]),
            final_time=float(settings.end_time),
            extra=dict(raw),
        )


register_backend("adaptdg", AdaptdgBackend)

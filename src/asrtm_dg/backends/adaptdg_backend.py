"""Backend running the adaptdg adaptive 2D loop (optional dependency, imported lazily).

``import asrtm_dg.backends.adaptdg_backend`` only registers the factory; adaptdg (and
through it dolfinx) is imported when the backend is instantiated.
"""

from __future__ import annotations

from asrtm_dg.coupling import ChemistryHooks, RunResult, RunSettings, register_backend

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


register_backend("adaptdg", AdaptdgBackend)

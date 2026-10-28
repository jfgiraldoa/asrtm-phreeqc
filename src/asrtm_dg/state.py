"""Plain data containers exchanged with the chemistry engine (arrays only)."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class ChemistrySnapshot:
    """Chemical state of N chemistry cells.

    Attributes
    ----------
    concentrations : (N, n_components) aqueous totals per component [mol/kgw].
    solids : solid-phase amounts by name (e.g. "calcite", "dolomite"), each (N,) [mol].
    ph : (N,) pH.
    si : saturation indices by phase name, each (N,).
    """

    concentrations: np.ndarray
    solids: dict[str, np.ndarray] = field(default_factory=dict)
    ph: np.ndarray | None = None
    si: dict[str, np.ndarray] = field(default_factory=dict)


@dataclass
class ReactionResult:
    """Outcome of one reaction step.

    `state` is the post-reaction snapshot; `increment` is the change in
    extensive aqueous content per component [mol] (post minus pre).
    """

    state: ChemistrySnapshot
    increment: np.ndarray

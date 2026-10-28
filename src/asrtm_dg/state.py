"""Plain data containers for chemistry snapshots (arrays only).

Provenance: snapshot dataclasses copied unchanged from asrtm-phreeqc-public @ a152b91:
ChemistrySnapshot (asrtm_phreeqc/chemistry.py), ExchangeChemistrySnapshot
(exchange_chemistry.py), EquilibriumChemistry2DSnapshot
(equilibrium_chemistry_2d.py), EasySnapshot (momas/chemistry.py).
ReactionResult is a skeleton container (not from the source).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ChemistrySnapshot:
    """Aqueous component and mineral state returned by PHREEQC."""

    concentrations: dict[str, np.ndarray]
    calcite: np.ndarray
    dolomite: np.ndarray
    carbonate: np.ndarray
    ph: np.ndarray
    saturation_index_calcite: np.ndarray
    saturation_index_dolomite: np.ndarray


@dataclass(frozen=True)
class ExchangeChemistrySnapshot:
    """Aqueous component totals returned by the PHREEQC reaction cells."""

    concentrations: dict[str, np.ndarray]
    molalities: dict[str, np.ndarray]


@dataclass(frozen=True)
class EquilibriumChemistry2DSnapshot:
    """Flattened states: solution mol/L water, EQUI minerals mol/reactor.

    molalities are mol/kg solvent water. PHREEQC's calculated solution volume
    is reported separately from the prescribed transport water volume.
    """

    concentrations: dict[str, np.ndarray]
    molalities: dict[str, np.ndarray]
    calcite: np.ndarray
    dolomite: np.ndarray
    carbonate: np.ndarray
    ph: np.ndarray
    saturation_index_calcite: np.ndarray
    saturation_index_dolomite: np.ndarray
    aqueous_moles_per_reactor: dict[str, np.ndarray] | None = None
    water_mass_kg: np.ndarray | None = None
    solution_volume_l: np.ndarray | None = None


@dataclass(frozen=True)
class EasySnapshot:
    primary: np.ndarray
    aqueous: np.ndarray
    surface: np.ndarray
    mobile: np.ndarray
    fixed: np.ndarray
    sites: np.ndarray
    water_mass_kg: np.ndarray
    spectator_mol_per_l: np.ndarray

    @property
    def total(self):
        return self.mobile+self.fixed


@dataclass
class ReactionResult:
    """Outcome of one reaction step (skeleton container).

    `state` is the post-reaction snapshot; `increment` is the change in
    extensive aqueous content per component [mol] (post minus pre).
    """

    state: ChemistrySnapshot
    increment: np.ndarray

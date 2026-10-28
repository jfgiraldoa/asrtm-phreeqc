"""Unit conversions with an explicit water volume (no porosity assumed)."""

from __future__ import annotations

import numpy as np


def mol_kgw_to_mol_m3(conc_kgw: np.ndarray, water_density: float = 1000.0) -> np.ndarray:
    """mol/kgw -> mol per m3 of water (multiply by water density [kg/m3])."""
    raise NotImplementedError("TODO")


def mol_m3_to_mol_kgw(conc_m3: np.ndarray, water_density: float = 1000.0) -> np.ndarray:
    """mol per m3 of water -> mol/kgw."""
    raise NotImplementedError("TODO")

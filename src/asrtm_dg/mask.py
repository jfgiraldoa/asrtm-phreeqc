"""Activity mask: which cells need chemistry."""

from __future__ import annotations

import numpy as np


def activity_mask(conc: np.ndarray, conc_ref: np.ndarray, water_volume: np.ndarray,
                  tol: float = 1e-10, min_water: float = 0.0) -> np.ndarray:
    """Boolean (N,) mask: True where chemistry must be solved.

    Dry cells (water_volume <= min_water) are always False.
    """
    raise NotImplementedError("TODO")

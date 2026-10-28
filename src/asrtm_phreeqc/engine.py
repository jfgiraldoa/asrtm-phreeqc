"""PhreeqcRM wrapper. PhreeqcRM is imported lazily inside methods."""

from __future__ import annotations

import numpy as np

from asrtm_phreeqc.state import ReactionResult


class ReactorPool:
    """Pool of PhreeqcRM reaction cells.

    Parameters
    ----------
    n_cells : number of chemistry cells.
    mode : "COPY" (one reactor per cell, state kept) or "MIX" (shared reactors,
        state reconstructed on each call).
    database : path to a PHREEQC database.
    input_file : PHREEQC input defining solutions, exchangers and phases.
    """

    def __init__(self, n_cells: int, mode: str = "COPY", database: str = "",
                 input_file: str = "") -> None:
        raise NotImplementedError("TODO: extract from phreeqnics chemistry modules")

    def react(self, conc: np.ndarray, water_volume: np.ndarray, dt: float,
              mask: np.ndarray | None = None) -> ReactionResult:
        """Advance chemistry by `dt`.

        `water_volume` is theta * V per cell [m3 of water], not porosity.
        Cells where `mask` is False are left untouched.
        """
        raise NotImplementedError("TODO")

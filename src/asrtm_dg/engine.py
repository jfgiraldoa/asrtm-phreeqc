"""PhreeqcRM engines (public entry). PhreeqcRM is imported lazily inside methods.

The concrete engines live in `asrtm_dg.engines.*` (copied from ASRTM-PHREEQC) and are
re-exported here. `ReactorPool` remains the skeleton stub of the future unified interface.
"""

from __future__ import annotations

import numpy as np

from asrtm_dg.engines.case4 import Case4Chemistry
from asrtm_dg.engines.engesgaard import EngesgaardPhreeqcRM
from asrtm_dg.engines.equilibrium_2d import EquilibriumCalciteDolomite2DPhreeqcRM
from asrtm_dg.engines.exchange import CationExchangePhreeqcRM
from asrtm_dg.engines.momas import MomasEasyPhreeqcRM
from asrtm_dg.engines.momas_model import EasyModel
from asrtm_dg.native_output import call_quietly_unless_failed
from asrtm_dg.state import ReactionResult

__all__ = [
    "Case4Chemistry",
    "CationExchangePhreeqcRM",
    "EasyModel",
    "EngesgaardPhreeqcRM",
    "EquilibriumCalciteDolomite2DPhreeqcRM",
    "MomasEasyPhreeqcRM",
    "ReactorPool",
    "call_quietly_unless_failed",
]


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

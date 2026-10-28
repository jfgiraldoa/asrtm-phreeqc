"""Conservative averaging between transport cells and chemistry cells.

Works on plain arrays (cell volumes and an index mapping); no mesh library.
"""

from __future__ import annotations

import numpy as np


def average_to_chemistry_cells(values: np.ndarray, volumes: np.ndarray,
                               mapping: np.ndarray, n_chem: int) -> np.ndarray:
    """Volume-weighted average of transport-cell `values` onto `n_chem` cells.

    `mapping[i]` is the chemistry cell of transport cell i.
    """
    raise NotImplementedError("TODO")


def scatter_to_transport_cells(chem_values: np.ndarray, mapping: np.ndarray) -> np.ndarray:
    """Copy chemistry-cell values back to the transport cells (inverse of mapping)."""
    raise NotImplementedError("TODO")

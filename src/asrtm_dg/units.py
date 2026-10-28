"""Unit conversions between PHREEQC mineral bases and bulk mol/m3.

Provenance: copied unchanged from asrtm-phreeqc-public @ a152b91,
`mineral_moles_per_kgw_to_bulk_mol_m3` (asrtm_phreeqc/chemistry.py) and
`mineral_moles_per_kgw_to_bulk_mol_m3_2d` (asrtm_phreeqc/equilibrium_chemistry_2d.py).
The two conventions differ and are kept as in the source. The water-volume
basis (ReactorVolumeBasis) lives in `asrtm_dg.geometry`.
"""

from __future__ import annotations

import numpy as np

# From asrtm_phreeqc/equilibrium_chemistry_2d.py (used by the _2d conversion).
POROSITY_2D = 0.3


def mineral_moles_per_kgw_to_bulk_mol_m3(
    values: np.ndarray,
    *,
    porosity: float,
) -> np.ndarray:
    """Convert the benchmark mineral basis to the bulk-volume plotting basis."""

    if not 0.0 < porosity < 1.0:
        raise ValueError("Porosity must lie in (0, 1) for mineral conversion")
    scale = 1000.0 * porosity / (1.0 - porosity)
    return scale * np.asarray(values, dtype=np.float64)


def mineral_moles_per_kgw_to_bulk_mol_m3_2d(values: np.ndarray) -> np.ndarray:
    """Legacy plotting scale only; despite its name, NOT a bulk inventory.

    EQUI outputs are mol/reactor. Use ReactorVolumeBasis.mineral_bulk_density
    for balances and porosity; this historical factor includes 1/(1-phi).
    """

    scale = 1000.0 * POROSITY_2D / (1.0 - POROSITY_2D)
    return scale * np.asarray(values, dtype=np.float64)

"""asrtm_dg: mesh-agnostic chemistry layer (PhreeqcRM) of ASRTM-PHREEQC.

Knows nothing about meshes or dolfinx. PhreeqcRM is imported lazily.
"""

from asrtm_dg.engine import ReactorPool
from asrtm_dg.mask import activity_mask
from asrtm_dg.state import ChemistrySnapshot, ReactionResult
from asrtm_dg.transfer import average_to_chemistry_cells, scatter_to_transport_cells
from asrtm_dg.units import mol_kgw_to_mol_m3, mol_m3_to_mol_kgw

__version__ = "0.0.1"

__all__ = [
    "ChemistrySnapshot",
    "ReactionResult",
    "ReactorPool",
    "__version__",
    "activity_mask",
    "average_to_chemistry_cells",
    "mol_kgw_to_mol_m3",
    "mol_m3_to_mol_kgw",
    "scatter_to_transport_cells",
]

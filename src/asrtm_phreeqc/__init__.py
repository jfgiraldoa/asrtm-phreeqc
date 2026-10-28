"""asrtm_phreeqc: mesh-agnostic chemistry layer (PhreeqcRM) of ASRTM-PHREEQC.

Knows nothing about meshes or dolfinx. PhreeqcRM is imported lazily.
"""

from asrtm_phreeqc.engine import ReactorPool
from asrtm_phreeqc.mask import activity_mask
from asrtm_phreeqc.state import ChemistrySnapshot, ReactionResult
from asrtm_phreeqc.transfer import average_to_chemistry_cells, scatter_to_transport_cells
from asrtm_phreeqc.units import mol_kgw_to_mol_m3, mol_m3_to_mol_kgw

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

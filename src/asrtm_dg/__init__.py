"""asrtm_dg: mesh-agnostic chemistry layer (PhreeqcRM) of ASRTM-PHREEQC.

Knows nothing about meshes or dolfinx. PhreeqcRM is imported lazily.
"""

from asrtm_dg.engine import (
    Case4Chemistry,
    CationExchangePhreeqcRM,
    EasyModel,
    EngesgaardPhreeqcRM,
    EquilibriumCalciteDolomite2DPhreeqcRM,
    MomasEasyPhreeqcRM,
    ReactorPool,
    call_quietly_unless_failed,
)
from asrtm_dg.coupling import (
    AdaptivitySettings,
    ChemistryHooks,
    RunResult,
    RunSettings,
    TransportBackend,
    available_backends,
    chemistry_hooks_from_engine,
    get_backend,
    register_backend,
    run_reactive_transport,
)
from asrtm_dg.coupling_1d import (
    AdaptivitySettings1D,
    ChemistryHooks1D,
    RunSettings1D,
    TransportBackend1D,
    chemistry_hooks_1d_from_engine,
    run_reactive_transport_1d,
)
from asrtm_dg.coupling_case4 import (
    ChemistryHooksCase4,
    RunSettingsCase4,
    TransportBackendCase4,
    chemistry_hooks_case4_from_engine,
    run_reactive_transport_case4,
)
from asrtm_dg.coupling_momas import (
    AdaptivitySettingsMomas,
    ChemistryHooksMomas,
    RunSettingsMomas,
    TransportBackendMomas,
    UniformSettingsMomas,
    chemistry_hooks_momas_from_engine,
    run_reactive_transport_momas,
)
from asrtm_dg.mask import activity_mask
from asrtm_dg.geometry import (
    MINERAL_MOLAR_VOLUMES_M3_MOL,
    PorosityUpdate,
    ReactorVolumeBasis,
    evolve_porosity,
)
from asrtm_dg.state import (
    ChemistrySnapshot,
    EasySnapshot,
    EquilibriumChemistry2DSnapshot,
    ExchangeChemistrySnapshot,
    ReactionResult,
)
from asrtm_dg.transfer import average_to_chemistry_cells, scatter_to_transport_cells
from asrtm_dg.units import (
    mineral_moles_per_kgw_to_bulk_mol_m3,
    mineral_moles_per_kgw_to_bulk_mol_m3_2d,
)

__version__ = "0.0.1"

__all__ = [
    "ChemistryHooksCase4",
    "RunSettingsCase4",
    "TransportBackendCase4",
    "chemistry_hooks_case4_from_engine",
    "run_reactive_transport_case4",
    "AdaptivitySettingsMomas",
    "ChemistryHooksMomas",
    "RunSettingsMomas",
    "TransportBackendMomas",
    "UniformSettingsMomas",
    "chemistry_hooks_momas_from_engine",
    "run_reactive_transport_momas",
    "AdaptivitySettings1D",
    "ChemistryHooks1D",
    "RunSettings1D",
    "TransportBackend1D",
    "chemistry_hooks_1d_from_engine",
    "run_reactive_transport_1d",
    "AdaptivitySettings",
    "ChemistryHooks",
    "RunResult",
    "RunSettings",
    "TransportBackend",
    "available_backends",
    "chemistry_hooks_from_engine",
    "get_backend",
    "register_backend",
    "run_reactive_transport",
    "Case4Chemistry",
    "CationExchangePhreeqcRM",
    "EasyModel",
    "EngesgaardPhreeqcRM",
    "EquilibriumCalciteDolomite2DPhreeqcRM",
    "MomasEasyPhreeqcRM",
    "call_quietly_unless_failed",
    "MINERAL_MOLAR_VOLUMES_M3_MOL",
    "ChemistrySnapshot",
    "EasySnapshot",
    "EquilibriumChemistry2DSnapshot",
    "ExchangeChemistrySnapshot",
    "PorosityUpdate",
    "ReactionResult",
    "ReactorPool",
    "ReactorVolumeBasis",
    "__version__",
    "activity_mask",
    "average_to_chemistry_cells",
    "evolve_porosity",
    "mineral_moles_per_kgw_to_bulk_mol_m3",
    "mineral_moles_per_kgw_to_bulk_mol_m3_2d",
    "scatter_to_transport_cells",
]

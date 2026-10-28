"""Reactor units and mineral-volume geometry, independent of MPI/PHREEQC.

The representative bulk volume is numerical and fixed in time. It need not
equal the geometric mesh-cell volume. Aqueous concentrations are mol/L water;
EQUI phase amounts are mol/reactor; inventories are mol/m3 bulk.

Provenance: copied unchanged from asrtm_phreeqc/porosity/geometry.py of
asrtm-phreeqc-public @ a152b91 (water-volume basis, volumes in litres).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np


# Crystal volumes from legacy/database/phreeqc.dat, PHASES / -Vm (cm3/mol).
# Calcite: 36.9; Dolomite: 64.5. Convert cm3 to m3, not litres to m3.
# These fixed crystal values do not model temperature/pressure dependence.
MINERAL_MOLAR_VOLUMES_M3_MOL = MappingProxyType(
    {"Calcite": 36.9e-6, "Dolomite": 64.5e-6}
)


def _field(values, shape, label):
    array = np.asarray(values, dtype=np.float64)
    if array.shape not in ((), shape) or not np.all(np.isfinite(array)):
        raise ValueError(f"{label} must be finite and scalar or have shape {shape}")
    return np.broadcast_to(array, shape).copy()


@dataclass(frozen=True)
class ReactorVolumeBasis:
    """Explicit fixed bulk volume and current water fraction for each reactor.

Only scalar broadcasting is allowed; transposed/mismatched grids are errors.
Saturation zero is excluded because concentration recovery divides by water.
"""

    porosity: np.ndarray
    representative_volume_l: np.ndarray
    saturation: np.ndarray | float = 1.0

    def __post_init__(self):
        shape = np.asarray(self.porosity).shape
        phi = _field(self.porosity, shape, "porosity")
        volume = _field(self.representative_volume_l, shape, "representative volume")
        saturation = _field(self.saturation, shape, "saturation")
        if np.any((phi <= 0.0) | (phi > 1.0)):
            raise ValueError("Porosity must lie in (0, 1]; no clipping is allowed")
        if np.any(volume <= 0.0):
            raise ValueError("Representative volume must be positive litres")
        if np.any((saturation <= 0.0) | (saturation > 1.0)):
            raise ValueError("Saturation must lie in (0, 1]")
        for name, array in (("porosity", phi), ("representative_volume_l", volume),
                            ("saturation", saturation)):
            array.setflags(write=False)
            object.__setattr__(self, name, array)

    @property
    def water_volume_l(self) -> np.ndarray:
        return self.porosity * self.saturation * self.representative_volume_l

    def mineral_bulk_density(self, moles_per_reactor) -> np.ndarray:
        moles = _field(moles_per_reactor, self.porosity.shape, "mineral moles")
        if np.any(moles < 0.0):
            raise ValueError("Mineral moles must be nonnegative")
        return 1000.0 * moles / self.representative_volume_l

    def aqueous_bulk_density(self, concentration_mol_l) -> np.ndarray:
        concentration = _field(concentration_mol_l, self.porosity.shape, "concentration")
        return 1000.0 * self.porosity * self.saturation * concentration

    def aqueous_concentration(self, bulk_density_mol_m3) -> np.ndarray:
        density = _field(bulk_density_mol_m3, self.porosity.shape, "aqueous bulk density")
        return density / (1000.0 * self.porosity * self.saturation)

    def with_porosity(self, porosity) -> ReactorVolumeBasis:
        """Change water fraction while retaining the original bulk volume."""
        return ReactorVolumeBasis(
            _field(porosity, self.porosity.shape, "porosity"),
            self.representative_volume_l, self.saturation,
        )


@dataclass(frozen=True)
class PorosityUpdate:
    porosity: np.ndarray
    solid_volume_change: np.ndarray
    volume_identity_residual: np.ndarray


def evolve_porosity(
    porosity,
    minerals_before_bulk_mol_m3: Mapping[str, np.ndarray],
    minerals_after_bulk_mol_m3: Mapping[str, np.ndarray],
    *,
    molar_volumes_m3_mol: Mapping[str, float],
    minimum: float = 0.0,
    maximum: float = 1.0,
) -> PorosityUpdate:
    """Update phi by mineral bulk inventory changes, retaining inert solids.

Bounds are (minimum, maximum]; invalid states raise, never clip. This is
geometry only: it neither changes solvent water nor solves a water balance.
"""
    if not np.isfinite(minimum) or not np.isfinite(maximum) or not 0 <= minimum < maximum <= 1:
        raise ValueError("Porosity bounds must satisfy 0 <= minimum < maximum <= 1")
    phi = np.asarray(porosity, dtype=np.float64)
    if not np.all(np.isfinite(phi)) or np.any((phi <= minimum) | (phi > maximum)):
        raise ValueError("Initial porosity lies outside the declared bounds")
    keys = set(minerals_before_bulk_mol_m3)
    if keys != set(minerals_after_bulk_mol_m3) or keys != set(molar_volumes_m3_mol):
        raise ValueError("Before/after minerals and molar volumes must have identical keys")
    delta_solid = np.zeros_like(phi)
    for name in sorted(keys):
        vm = float(molar_volumes_m3_mol[name])
        if not np.isfinite(vm) or vm <= 0.0:
            raise ValueError(f"Molar volume for {name} must be positive m3/mol")
        before = _field(minerals_before_bulk_mol_m3[name], phi.shape, name)
        after = _field(minerals_after_bulk_mol_m3[name], phi.shape, name)
        if np.any(before < 0.0) or np.any(after < 0.0):
            raise ValueError(f"Mineral {name} has negative bulk inventory")
        delta_solid += vm * (after - before)
    updated = phi - delta_solid
    if not np.all(np.isfinite(updated)) or np.any((updated <= minimum) | (updated > maximum)):
        raise ValueError("Updated porosity lies outside the declared bounds; no clipping is allowed")
    return PorosityUpdate(updated, delta_solid, updated - phi + delta_solid)

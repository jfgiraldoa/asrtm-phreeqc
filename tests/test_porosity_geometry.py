"""Copied from asrtm-phreeqc-public tests/test_porosity_geometry.py (imports adapted)."""
import unittest

import numpy as np

from asrtm_dg.geometry import ReactorVolumeBasis, evolve_porosity


class PorosityGeometryTests(unittest.TestCase):
    def test_fixed_reactor_volume_and_water_inventory(self):
        basis = ReactorVolumeBasis([0.3, 0.4], [10.0, 2.0], [1.0, 0.5])
        updated = basis.with_porosity([0.6, 0.2])
        inventory = basis.aqueous_bulk_density([0.01, 0.02])
        np.testing.assert_allclose(updated.aqueous_concentration(inventory), [0.005, 0.04])
        np.testing.assert_array_equal(updated.representative_volume_l, basis.representative_volume_l)
        np.testing.assert_allclose(basis.mineral_bulk_density([0.2, 0.2]), [20.0, 100.0])

    def test_dissolution_precipitation_and_solid_volume_identity(self):
        phi = np.full(3, 0.3)
        before = {"Calcite": np.ones(3)}
        after = {"Calcite": np.array([0.0, 2.0, 1.0])}
        change = evolve_porosity(phi, before, after, molar_volumes_m3_mol={"Calcite": 36.9e-6})
        np.testing.assert_allclose(change.porosity, [0.3000369, 0.2999631, 0.3])
        np.testing.assert_allclose(change.volume_identity_residual, 0.0, atol=3e-17)
        np.testing.assert_array_equal(phi, np.full(3, 0.3))

    def test_invalid_volume_porosity_and_mineral_are_rejected(self):
        for phi, volume in [(0.0, 1.0), (1.1, 1.0), (0.3, 0.0), (np.nan, 1.0)]:
            with self.assertRaises(ValueError):
                ReactorVolumeBasis(phi, volume)
        with self.assertRaises(ValueError):
            ReactorVolumeBasis([0.3], 1.0).mineral_bulk_density([-1.0])
        with self.assertRaises(ValueError):
            evolve_porosity([0.3], {"M": [0.0]}, {"M": [1.0]}, molar_volumes_m3_mol={"M": 1.0})

"""Adapted from asrtm-phreeqc-public tests/test_engesgaard_units.py (unit parts only)."""

import numpy as np
import pytest

import asrtm_dg as ap

# Engesgaard constants (case-specific, from asrtm_phreeqc/chemistry.py).
ENGESGAARD_POROSITY = 0.32
ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW = 1.220005e-4


def test_initial_calcite_converts_to_manuscript_plateau():
    converted = ap.mineral_moles_per_kgw_to_bulk_mol_m3(
        np.asarray([ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW]),
        porosity=ENGESGAARD_POROSITY,
    )
    assert float(converted[0]) == pytest.approx(5.7412e-2, abs=5e-13)


def test_invalid_porosity_is_rejected():
    with pytest.raises(ValueError):
        ap.mineral_moles_per_kgw_to_bulk_mol_m3(np.asarray([1.0]), porosity=1.0)


def test_2d_legacy_scale():
    out = ap.mineral_moles_per_kgw_to_bulk_mol_m3_2d(np.array([1.0, 2.0]))
    np.testing.assert_allclose(out, 1000.0 * 0.3 / 0.7 * np.array([1.0, 2.0]))

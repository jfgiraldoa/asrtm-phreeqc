import numpy as np

import asrtm_dg as ap


def test_easy_snapshot_total():
    a = np.arange(3.0)
    snap = ap.EasySnapshot(a, a, a, a, 2 * a, a, a, a)
    np.testing.assert_array_equal(snap.total, 3 * a)


def test_snapshots_construct():
    a = np.zeros(2)
    ap.ChemistrySnapshot({"Ca": a}, a, a, a, a, a, a)
    ap.ExchangeChemistrySnapshot({"Ca": a}, {"Ca": a})
    s = ap.EquilibriumChemistry2DSnapshot({"Ca": a}, {"Ca": a}, a, a, a, a, a, a)
    assert s.water_mass_kg is None

import numpy as np
import pytest

import asrtm_phreeqc as ap


@pytest.mark.xfail(raises=NotImplementedError, reason="TODO: implement units", strict=True)
def test_units_round_trip():
    c = np.array([1e-3, 2e-3])
    np.testing.assert_allclose(ap.mol_m3_to_mol_kgw(ap.mol_kgw_to_mol_m3(c)), c)

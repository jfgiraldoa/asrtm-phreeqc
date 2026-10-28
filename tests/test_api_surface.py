import numpy as np
import pytest

import asrtm_phreeqc as ap


@pytest.mark.parametrize("name", ap.__all__)
def test_public_names_exist(name):
    assert hasattr(ap, name)


def test_stubs_raise():
    a = np.zeros(2)
    with pytest.raises(NotImplementedError):
        ap.ReactorPool(2)
    with pytest.raises(NotImplementedError):
        ap.mol_kgw_to_mol_m3(a)
    with pytest.raises(NotImplementedError):
        ap.activity_mask(a, a, a)
    with pytest.raises(NotImplementedError):
        ap.average_to_chemistry_cells(a, a, np.zeros(2, int), 1)
    with pytest.raises(NotImplementedError):
        ap.scatter_to_transport_cells(a, np.zeros(2, int))

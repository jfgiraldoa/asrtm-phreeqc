"""Engine tests. Pure-env tests run anywhere; PhreeqcRM tests need phreeqcrm and
ASRTM_PHREEQC_DATABASE (path to phreeqc.dat). Case 4 / MoMaS reaction tests additionally need
ASRTM_CASE4_DATA / ASRTM_MOMAS_SPEC.
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from asrtm_dg.engines.case4 import darcy_flux_m_s, permeability_m2
from asrtm_dg.engines.engesgaard import (
    ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW,
    ENGESGAARD_POROSITY,
    TRANSPORTED_COMPONENTS,
    EngesgaardPhreeqcRM,
    mineral_moles_per_kgw_to_bulk_mol_m3,
)
from asrtm_dg.engines.equilibrium_2d import (
    COMPONENTS_2D,
    INITIAL_CALCITE_MOL_PER_KGW_2D,
    EquilibriumCalciteDolomite2DPhreeqcRM,
)
from asrtm_dg.engines.exchange import EXCHANGE_COMPONENTS, CationExchangePhreeqcRM

# ---- pure-env tests (adapted from the source test suite) ----


def test_import_does_not_need_phreeqcrm():
    code = "import sys, asrtm_dg; assert 'phreeqcrm' not in sys.modules"
    src = str(Path(__file__).resolve().parents[1] / "src")
    env = dict(os.environ, PYTHONPATH=src)
    subprocess.run([sys.executable, "-c", code], check=True, env=env)


def test_snapshot_and_unit_definitions_are_shared_with_state_and_units():
    import asrtm_dg.engines.engesgaard as eng
    import asrtm_dg.units as units

    assert eng.mineral_moles_per_kgw_to_bulk_mol_m3 is units.mineral_moles_per_kgw_to_bulk_mol_m3
    assert eng.ChemistrySnapshot.__module__ == "asrtm_dg.state"


def test_engesgaard_initial_calcite_converts_to_manuscript_plateau():
    converted = mineral_moles_per_kgw_to_bulk_mol_m3(
        np.asarray([ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW]), porosity=ENGESGAARD_POROSITY
    )
    assert float(converted[0]) == pytest.approx(5.7412e-2, abs=1e-12)


def test_engesgaard_input_uses_reactive_inventory():
    assert "Calcite 0 1.2200050e-04" in EngesgaardPhreeqcRM._initial_phreeqc_input()


def test_2d_phreeqc_definition_is_equilibrium_for_both_minerals():
    text = EquilibriumCalciteDolomite2DPhreeqcRM._initial_phreeqc_input()
    assert "EQUILIBRIUM_PHASES 1" in text
    assert f"Calcite 0 {INITIAL_CALCITE_MOL_PER_KGW_2D:.8e}" in text
    assert "Dolomite 0 0" in text
    assert "KINETICS" not in text
    assert "Ca 1.22e-4" in text and "Mg 0.001" in text


def test_case4_flow_helpers():
    q0 = darcy_flux_m_s(np.full(4, 0.35))
    assert q0 > 0
    assert darcy_flux_m_s(np.full(4, 0.30)) < q0
    with pytest.raises(ValueError):
        permeability_m2(np.array([0.0, 0.3]))


def test_case4_requires_data_files(tmp_path):
    from asrtm_dg.engines.case4 import require_case4_data

    with pytest.raises(FileNotFoundError, match="ASRTM_CASE4_DATA"):
        require_case4_data(tmp_path)


# ---- PhreeqcRM tests ----


@pytest.fixture(scope="module")
def database():
    pytest.importorskip("phreeqcrm")
    path = os.environ.get("ASRTM_PHREEQC_DATABASE")
    if not path or not Path(path).is_file():
        pytest.skip("set ASRTM_PHREEQC_DATABASE to an existing phreeqc.dat")
    return path


def _perturbed(concentrations, names, seed):
    rng = np.random.default_rng(seed)
    return {n: concentrations[n] * (1 + 0.2 * rng.random(concentrations[n].shape)) for n in names}


@pytest.mark.parametrize(
    ("factory", "names", "dt"),
    [
        (lambda db: EngesgaardPhreeqcRM(cells=4, database=db), TRANSPORTED_COMPONENTS, 500.0),
        (lambda db: CationExchangePhreeqcRM(cells=4, database=db), EXCHANGE_COMPONENTS, 300.0),
        (
            lambda db: EquilibriumCalciteDolomite2DPhreeqcRM(shape=(2, 2), database=db),
            COMPONENTS_2D,
            538.46,
        ),
    ],
    ids=["engesgaard", "exchange", "equilibrium_2d"],
)
def test_engine_is_deterministic_and_rejects_bad_input(database, factory, names, dt):
    results = []
    for _ in range(2):
        engine = factory(database)
        snap = engine.snapshot
        for step in range(2):
            snap = engine.react(_perturbed(snap.concentrations, names, step), time_step=dt)
        results.append(snap)
        assert all(np.all(np.isfinite(v)) for v in snap.concentrations.values())
    for name in results[0].concentrations:
        assert np.array_equal(results[0].concentrations[name], results[1].concentrations[name])
    engine = factory(database)
    good = _perturbed(engine.snapshot.concentrations, names, 0)
    with pytest.raises(ValueError, match="time step"):
        engine.react(good, time_step=0.0)
    with pytest.raises(KeyError):
        engine.react({}, time_step=1.0)
    neg = {n: v.copy() for n, v in good.items()}
    neg[names[0]][0] = -1.0
    with pytest.raises(ValueError, match="negative"):
        engine.react(neg, time_step=1.0)


def test_engesgaard_rejects_missing_database(tmp_path):
    pytest.importorskip("phreeqcrm")
    with pytest.raises(FileNotFoundError):
        EngesgaardPhreeqcRM(cells=2, database=tmp_path / "missing.dat")


def test_case4_reaction_balances_elements():
    pytest.importorskip("phreeqcrm")
    from asrtm_dg.engines import case4

    if not os.environ.get("ASRTM_CASE4_DATA"):
        pytest.skip("set ASRTM_CASE4_DATA to the folder with the Case 4 benchmark inputs")
    chem = case4.Case4Chemistry(cells=2)
    porosity = np.full(2, case4.INITIAL_POROSITY)
    _, minerals, balance = chem.react(
        chem.concentrations.copy(), porosity, chem.minerals_mol, 0.0, 21600.0
    )
    assert set(minerals) == {"Calcite", "Gypsum"}
    for element in ("C", "Ca", "S"):
        assert balance[element]["relative"].max() < 1e-6


def test_momas_reaction_runs():
    pytest.importorskip("phreeqcrm")
    spec = os.environ.get("ASRTM_MOMAS_SPEC")
    if not spec or not Path(spec).is_file():
        pytest.skip("set ASRTM_MOMAS_SPEC to the MoMaS Easy spec.json")
    from asrtm_dg.engines.momas import MomasEasyPhreeqcRM
    from asrtm_dg.engines.momas_model import EasyModel

    chem = MomasEasyPhreeqcRM(
        EasyModel.read(spec), ("A", "B", "inlet"), representative_volume_l=np.full(3, 10.0)
    )
    snap = chem.react(chem.snapshot.mobile)
    assert np.all(np.isfinite(snap.mobile))

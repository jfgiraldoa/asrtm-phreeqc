"""Opt-in 1D DG/PhreeqcRM reproduction driver for Xie B2 Case 4.

This module deliberately leaves the fixed-porosity transport solvers intact.
It advances component concentrations with conservative DG1 transport, invokes
the official Case 4 kinetic database in each cell, then updates mineral volume,
porosity, and Kozeny-Carman Darcy flux for the following step.

Provenance: copied from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/porosity/case4.py.
Deviation: `run_case4` (which imported the unextracted `.coupling` driver) is omitted.
Benchmark inputs are NOT bundled: set ASRTM_CASE4_DATA to the folder with
phreeqc_database.txt and initial_solutions.phrq.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import os

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
REQUIRED_FILES = ("phreeqc_database.txt", "initial_solutions.phrq")
# Third-party benchmark inputs are not distributed here: set ASRTM_CASE4_DATA (see
# examples/case4_porosity/README.md). B1 uses data/external/xie_b1 under the same variable.
CASE_DIR = Path(os.environ.get("ASRTM_CASE4_DATA", REPO_ROOT / "data" / "external" / "xie_b2_case4"))


def require_case4_data(case_dir=None):
    """Raise a clear error unless the two benchmark input files exist in ``case_dir``."""
    case_dir = Path(CASE_DIR if case_dir is None else case_dir)
    missing = [f for f in REQUIRED_FILES if not (case_dir / f).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Case 4 input file(s) not found in {case_dir}: {', '.join(missing)}. "
            "The Case 4 example requires the PHREEQC database (phreeqc_database.txt) and initial solutions "
            "(initial_solutions.phrq) of the benchmark of Xie et al. (2015), which are not redistributed "
            "here; set ASRTM_CASE4_DATA to the folder that contains them.")


DB_PATH = CASE_DIR / "phreeqc_database.txt"
SOLUTION_PATH = CASE_DIR / "initial_solutions.phrq"

LENGTH_M = 2.0
INITIAL_POROSITY = 0.35
INITIAL_CALCITE_VF = 0.30
INERT_VF = 0.35
K0_M2 = 1.18602e-11
P_IN_PA = 68.89707238
P_OUT_PA = 0.0
MU_PA_S = 1.0e-3
VM_M3_MOL = {"Calcite": 36.93336e-6, "Gypsum": 74.21216e-6}


def _check(rm, status: int, action: str) -> None:
    if status != 0:
        raise RuntimeError(f"PhreeqcRM failed to {action}: {status}; {rm.GetErrorString()}")


def _kinetics_input(cells: int) -> str:
    calcite_m = INITIAL_CALCITE_VF / VM_M3_MOL["Calcite"] * 1e-3 / INITIAL_POROSITY
    parts = []
    for cell in range(cells):
        parts.append(
            f"KINETICS {cell}\n"
            f"Calcite\n -m {calcite_m:.17g}\n -m0 {calcite_m:.17g}\n"
            # Exact upstream initializer; update_kinetics_parameters is called
            # before the first reactive RunCells and replaces this with Ae.
            f" -parms {0.1 / (INITIAL_CALCITE_VF + 1e-30):.17g} 0\n -tol 1e-10\n"
            " -cvode true\n -cvode_steps 500\n"
            "Gypsum\n -m 0\n -m0 0\n -parms 1e29 0\n -tol 1e-10\n"
            " -cvode true\n -cvode_steps 500\n"
        )
    return "\n".join(parts) + "END\n"


@dataclass
class Case4Chemistry:
    """PhreeqcRM chemistry on one representative litre per 1D cell."""

    cells: int

    def __post_init__(self):
        if not 2 <= self.cells <= 80:
            raise ValueError("Case 4 provides resident solution recipes for 2 to 80 cells")
        from phreeqcrm import PhreeqcRM

        require_case4_data()
        self.rm = PhreeqcRM(self.cells, 1)
        _check(self.rm, self.rm.SetErrorHandlerMode(0), "set error mode")
        _check(self.rm, self.rm.SetScreenOn(False), "disable screen output")
        _check(self.rm, self.rm.LoadDatabase(str(DB_PATH.resolve())), "load Case 4 database")
        _check(self.rm, self.rm.SetUnitsSolution(2), "set mol/L solution units")
        _check(self.rm, self.rm.SetUnitsKinetics(1), "set mol/L-water kinetic units")
        _check(self.rm, self.rm.SetPorosity(np.full(self.cells, INITIAL_POROSITY)), "set initial porosity")
        _check(self.rm, self.rm.SetSaturationUser(np.ones(self.cells)), "set full saturation")
        _check(self.rm, self.rm.SetRepresentativeVolume(np.ones(self.cells)), "set representative volume")
        self.rm.UseSolutionDensityVolume(False)
        input_text = SOLUTION_PATH.read_text() + _kinetics_input(self.cells) + (
            "SELECTED_OUTPUT 0\n -reset false\n -pH true\nEND\n"
            "SELECTED_OUTPUT 2\n -reset false\n -kin Calcite Gypsum\nEND\n"
        )
        _check(self.rm, self.rm.RunString(True, True, True, input_text), "define solutions and kinetics")
        _check(self.rm, self.rm.SetSelectedOutputOn(True), "enable selected output")
        self.rm.FindComponents()
        self.components = tuple(str(v) for v in self.rm.GetComponents())
        self.ncomponents = len(self.components)
        self.component_index = {v: i for i, v in enumerate(self.components)}
        if not {"C", "Ca", "S"}.issubset(self.component_index):
            raise RuntimeError(f"Unexpected components from Case 4 database: {self.components}")
        # Cell i receives resident solution i+1, and kinetic assemblage i.
        initial = np.full(7 * self.cells, -1, dtype=np.int32)
        initial[:self.cells] = np.arange(1, self.cells + 1, dtype=np.int32)
        initial[6 * self.cells:] = np.arange(self.cells, dtype=np.int32)
        _check(self.rm, self.rm.InitialPhreeqc2Module(initial), "map initial cell states")
        self._set_kinetic_area(
            np.full(self.cells, INITIAL_POROSITY),
            {"Calcite": np.full(self.cells, INITIAL_CALCITE_VF / VM_M3_MOL["Calcite"] * 1e-3),
             "Gypsum": np.zeros(self.cells)},
        )
        _check(self.rm, self.rm.SetTimeStep(0.0), "set initial chemistry time step")
        _check(self.rm, self.rm.SetTime(0.0), "set initial chemistry time")
        _check(self.rm, self.rm.RunCells(), "initialize aqueous states")
        self.concentrations = np.asarray(self.rm.GetConcentrations(), dtype=float).reshape(
            self.ncomponents, self.cells
        ).copy()
        # Boundary recipe SOLUTION 0 supplies the transported inlet composition.
        boundary = np.zeros(1, dtype=np.int32)
        boundary_concentrations = np.asarray(
            self.rm.InitialPhreeqc2Concentrations(boundary), dtype=float
        )
        self.inlet = boundary_concentrations.reshape(self.ncomponents, 1)[:, 0].copy()
        self.minerals_mol = self._read_minerals()

    def _read_minerals(self) -> dict[str, np.ndarray]:
        _check(self.rm, self.rm.SetCurrentSelectedOutputUserNumber(2), "select mineral output")
        values = np.asarray(self.rm.GetSelectedOutput(), dtype=float)
        rows, cols = int(self.rm.GetSelectedOutputRowCount()), int(self.rm.GetSelectedOutputColumnCount())
        # PHREEQC's C/Fortran-compatible result buffer stores one whole output
        # column at a time (the indexing of the benchmark code).
        values = values.reshape(cols, rows).T
        headings = tuple(str(v).lower() for v in self.rm.GetSelectedOutputHeadings())
        result = {}
        for name in ("Calcite", "Gypsum"):
            matches = [i for i, heading in enumerate(headings) if name.lower() in heading]
            if not matches:
                raise RuntimeError(f"No {name} column in selected output {headings}")
            result[name] = values[:, matches[0]].copy()
        if rows != self.cells:
            raise RuntimeError(f"Expected {self.cells} selected-output rows, got {rows}")
        return result

    def _set_kinetic_area(self, porosity: np.ndarray, minerals_mol: dict[str, np.ndarray]):
        calcite_vf = minerals_mol["Calcite"] * VM_M3_MOL["Calcite"] * 1e3
        area_calcite = 0.1 * np.power(calcite_vf / INITIAL_CALCITE_VF, 0.667)
        # Upstream Mingliang law holds A=A0 for phases initialized at zero.
        area_gypsum = np.full(self.cells, 0.1)
        lines = []
        for i in range(self.cells):
            lines.append(
                f"KINETICS_MODIFY {i}\n -component Calcite\n"
                f" -d_params {area_calcite[i]:.17g} 0\nEND\n"
                f"KINETICS_MODIFY {i}\n -component Gypsum\n"
                f" -d_params {area_gypsum[i]:.17g} 0\nEND\n"
            )
        _check(self.rm, self.rm.RunString(True, True, True, "\n".join(lines) + "END\n"),
               "update Case 4 surface-area parameters")

    def react(self, concentrations: np.ndarray, porosity: np.ndarray,
              minerals_mol: dict[str, np.ndarray], time_s: float, dt_s: float):
        self._set_kinetic_area(porosity, minerals_mol)
        _check(self.rm, self.rm.SetPorosity(np.asarray(porosity, dtype=float)), "set current porosity")
        flattened = np.asarray(concentrations, dtype=float).reshape(-1).tolist()
        _check(self.rm, self.rm.SetConcentrations(flattened), "set transported component concentrations")
        _check(self.rm, self.rm.SetTimeStep(float(dt_s)), "set kinetic timestep")
        _check(self.rm, self.rm.SetTime(float(time_s)), "set chemistry time")
        _check(self.rm, self.rm.RunCells(), "run spatial Case 4 reactions")
        aqueous = np.asarray(self.rm.GetConcentrations(), dtype=float).reshape(
            self.ncomponents, self.cells
        ).copy()
        minerals = self._read_minerals()
        before = {
            "C": concentrations[self.component_index["C"]] * porosity + minerals_mol["Calcite"],
            "Ca": concentrations[self.component_index["Ca"]] * porosity
                 + minerals_mol["Calcite"] + minerals_mol["Gypsum"],
            "S": concentrations[self.component_index["S"]] * porosity + minerals_mol["Gypsum"],
        }
        after = {
            "C": aqueous[self.component_index["C"]] * porosity + minerals["Calcite"],
            "Ca": aqueous[self.component_index["Ca"]] * porosity
                 + minerals["Calcite"] + minerals["Gypsum"],
            "S": aqueous[self.component_index["S"]] * porosity + minerals["Gypsum"],
        }
        balance = {
            element: {
                "absolute_mol_per_reactor":np.abs(after[element] - before[element]),
                "relative":np.abs(after[element] - before[element])
                           / np.maximum(np.abs(before[element]), 1e-30),
            }
            for element in before
        }
        return aqueous, minerals, balance


def permeability_m2(porosity: np.ndarray) -> np.ndarray:
    phi = np.asarray(porosity, dtype=float)
    if phi.ndim != 1 or not phi.size or not np.all(np.isfinite(phi)) or np.any((phi <= 0) | (phi >= 1)):
        raise ValueError("Case 4 porosity must be a finite vector strictly between zero and one")
    return K0_M2 * (phi / INITIAL_POROSITY) ** 3 * ((1 - INITIAL_POROSITY) / (1 - phi)) ** 2


def darcy_flux_m_s(porosity: np.ndarray) -> float:
    """Steady 1D Darcy flux under pressure boundaries; q is continuous in x."""
    k = permeability_m2(porosity)
    resistance = np.sum(np.diff(np.linspace(0, LENGTH_M, len(k) + 1)) / k)
    return (P_IN_PA - P_OUT_PA) / (MU_PA_S * resistance)


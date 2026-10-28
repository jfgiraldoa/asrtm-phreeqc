"""PHREEQC coupling for the Engesgaard calcite--dolomite benchmark.

Provenance: copied from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/chemistry.py.
Snapshot/unit definitions now live in asrtm_dg.state / asrtm_dg.units.
"""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import numpy as np

from asrtm_dg.state import ChemistrySnapshot
from asrtm_dg.units import mineral_moles_per_kgw_to_bulk_mol_m3  # noqa: F401  (re-exported)


TRANSPORTED_COMPONENTS = ("Ca", "C", "Cl", "Mg")
ENGESGAARD_POROSITY = 0.32
ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW = 1.220005e-4


class EngesgaardPhreeqcRM:
    """Stateful PHREEQC reaction module for one chemistry cell per grid cell.

    The chemical definitions come from ``legacy/MainCase/Cases.py``. PHREEQC's
    kinetic ``TIME`` variable is used for integration; PhreeqcRM supplies the
    physical time step through ``SetTimeStep``.
    """

    def __init__(
        self,
        *,
        cells: int,
        database: str | Path,
        porosity: float = ENGESGAARD_POROSITY,
        threads: int = 1,
    ) -> None:
        if cells <= 0:
            raise ValueError("The chemistry cell count must be positive")
        if not 0.0 < porosity <= 1.0:
            raise ValueError("Porosity must lie in (0, 1]")

        database_path = Path(database).resolve()
        if not database_path.is_file():
            raise FileNotFoundError(f"PHREEQC database not found: {database_path}")

        try:
            from phreeqcrm import PhreeqcRM
        except ImportError as exc:
            raise RuntimeError(
                "PhreeqcRM is required for reactive runs. Install the native "
                "conda-forge package in the active FEniCSx environment."
            ) from exc

        self.cells = cells
        self.porosity = porosity
        self.database = database_path
        self._time = 0.0
        self._rm = PhreeqcRM(cells, threads)

        self._check(self._rm.SetErrorHandlerMode(0), "set error-handler mode")
        self._check(self._rm.SetScreenOn(False), "disable PHREEQC screen output")
        self._check(self._rm.LoadDatabase(str(database_path)), "load database")

        # Transported aqueous components are expressed in mol/L. A
        # representative volume of 1/porosity L retains one litre of pore water
        # per chemistry cell, matching the legacy one-kilogram-water convention.
        self._check(self._rm.SetUnitsSolution(2), "set aqueous units to mol/L")
        self._check(self._rm.SetUnitsPPassemblage(1), "set equilibrium-phase units")
        self._check(self._rm.SetUnitsKinetics(1), "set kinetic-phase units")
        self._check(
            self._rm.SetPorosity(np.full(cells, porosity, dtype=np.float64)),
            "set porosity",
        )
        self._check(
            self._rm.SetSaturationUser(np.ones(cells, dtype=np.float64)),
            "set saturation",
        )
        self._check(
            self._rm.SetRepresentativeVolume(
                np.full(cells, 1.0 / porosity, dtype=np.float64)
            ),
            "set representative volume",
        )
        # The current Python wrapper returns ``None`` for this setter even
        # though the underlying C++ method reports a status code.
        self._rm.UseSolutionDensityVolume(False)

        self._check(
            self._rm.RunString(True, True, True, self._initial_phreeqc_input()),
            "define initial and boundary chemistry",
        )
        self._check(
            self._rm.RunString(True, False, False, self._selected_output_input()),
            "define selected chemistry output",
        )
        self._check(self._rm.SetSelectedOutputOn(True), "enable selected output")

        component_count = self._rm.FindComponents()
        if component_count <= 0:
            raise RuntimeError(self._error_message("find PHREEQC components"))
        self.components = tuple(str(value) for value in self._rm.GetComponents())
        missing = set(TRANSPORTED_COMPONENTS).difference(self.components)
        if missing:
            raise RuntimeError(f"PHREEQC did not expose transported components: {missing}")

        initial_conditions = np.full(7 * cells, -1, dtype=np.int32)
        initial_conditions[0 * cells : 1 * cells] = 10  # SOLUTION 10
        initial_conditions[1 * cells : 2 * cells] = 1   # EQUILIBRIUM_PHASES 1
        initial_conditions[6 * cells : 7 * cells] = 1   # KINETICS 1
        self._check(
            self._rm.InitialPhreeqc2Module(initial_conditions),
            "transfer initial chemistry to reaction cells",
        )

        # Establish equilibrium without advancing the dolomite kinetics.
        self._check(self._rm.SetTimeStep(0.0), "set zero initialization timestep")
        self._check(self._rm.SetTime(0.0), "set initial time")
        self._check(self._rm.RunCells(), "equilibrate initial chemistry")

        boundary_flat = np.asarray(
            self._rm.InitialPhreeqc2Concentrations(np.asarray([0], dtype=np.int32)),
            dtype=np.float64,
        )
        self.boundary = {
            name: float(boundary_flat[index])
            for index, name in enumerate(self.components)
        }
        self._snapshot = self._read_snapshot()

    @property
    def snapshot(self) -> ChemistrySnapshot:
        return self._snapshot

    def react(
        self,
        transported: Mapping[str, np.ndarray],
        *,
        time_step: float,
    ) -> ChemistrySnapshot:
        """Replace transported component totals and run one PHREEQC step."""

        if time_step <= 0:
            raise ValueError("The chemistry time step must be positive")

        state = self._concentration_matrix()
        for name in TRANSPORTED_COMPONENTS:
            if name not in transported:
                raise KeyError(f"Missing transported PHREEQC component: {name}")
            values = np.asarray(transported[name], dtype=np.float64)
            if values.shape != (self.cells,):
                raise ValueError(
                    f"Component {name} has shape {values.shape}; expected {(self.cells,)}"
                )
            if not np.all(np.isfinite(values)):
                raise ValueError(f"Component {name} contains non-finite concentrations")
            if np.any(values < 0.0):
                raise ValueError(
                    f"Component {name} contains negative transported concentrations; "
                    "the chemistry adapter will not clip them silently"
                )
            component_index = self.components.index(name)
            state[component_index, :] = values

        self._check(
            self._rm.SetConcentrations(state.reshape(-1)),
            "transfer transported concentrations to PHREEQC",
        )
        self._check(self._rm.SetTimeStep(float(time_step)), "set reaction timestep")
        self._time += float(time_step)
        self._check(self._rm.SetTime(self._time), "set reaction time")
        self._check(self._rm.RunCells(), "run PHREEQC reaction cells")
        self._snapshot = self._read_snapshot()
        return self._snapshot

    def _concentration_matrix(self) -> np.ndarray:
        values = np.asarray(self._rm.GetConcentrations(), dtype=np.float64)
        expected = len(self.components) * self.cells
        if values.size != expected:
            raise RuntimeError(
                f"PHREEQC returned {values.size} concentrations; expected {expected}"
            )
        return values.reshape((len(self.components), self.cells)).copy()

    def _read_snapshot(self) -> ChemistrySnapshot:
        matrix = self._concentration_matrix()
        concentrations = {
            name: matrix[index, :].copy()
            for index, name in enumerate(self.components)
        }

        self._check(
            self._rm.SetCurrentSelectedOutputUserNumber(1),
            "select chemistry output 1",
        )
        headings = tuple(str(value) for value in self._rm.GetSelectedOutputHeadings())
        raw = np.asarray(self._rm.GetSelectedOutput(), dtype=np.float64)
        expected = len(headings) * self.cells
        if raw.size != expected:
            raise RuntimeError(
                f"PHREEQC returned {raw.size} selected-output values; expected {expected}"
            )
        columns = raw.reshape((len(headings), self.cells))
        selected = {name: columns[index, :].copy() for index, name in enumerate(headings)}

        def require(name: str) -> np.ndarray:
            if name not in selected:
                raise RuntimeError(
                    f"PHREEQC selected output is missing {name!r}; headings={headings}"
                )
            return selected[name]

        return ChemistrySnapshot(
            concentrations=concentrations,
            calcite=require("Calcite"),
            dolomite=require("Dolomite"),
            carbonate=require("CO3-2"),
            ph=require("pH"),
            saturation_index_calcite=require("SI_Calcite"),
            saturation_index_dolomite=require("SI_Dolomite"),
        )

    def _check(self, status: int, operation: str) -> None:
        if status < 0:
            raise RuntimeError(self._error_message(operation))

    def _error_message(self, operation: str) -> str:
        details = str(self._rm.GetErrorString()).strip()
        return f"Failed to {operation}: {details or 'unknown PhreeqcRM error'}"

    @staticmethod
    def _initial_phreeqc_input() -> str:
        return f"""
SOLUTION 0 Engesgaard inflow
    temp 25
    pH 7 charge
    pe 4
    units mol/kgw
    Ca 1e-10
    C 1e-10
    Cl 0.002
    Mg 0.001

SOLUTION 10 Engesgaard initial pore water
    temp 25
    pH 7 charge
    pe 4
    units mol/kgw
    Ca 1.23e-4
    C 1.23e-4
    Cl 1e-12
    Mg 1e-12

RATES
    Dolomite
    -start
    10 logK25 = -3.19
    20 ny = 0.5
    30 mech_a = (10^logK25) * ACT("H+")^ny
    40 logK25 = -7.53
    50 mech_b = (10^logK25)
    60 rate = mech_a + mech_b
    70 teta = 1
    80 eta = 1
    90 Area = 0.001
    100 rate = Area * rate * (1 - SR("Dolomite")^teta)^eta
    110 delta_moles = rate * TIME
    120 SAVE delta_moles
    -end

EQUILIBRIUM_PHASES 1
    Calcite 0 {ENGESGAARD_INITIAL_CALCITE_MOL_PER_KGW:.7e}

KINETICS 1
    Dolomite
        -m 0
        -m0 0
END
"""

    @staticmethod
    def _selected_output_input() -> str:
        return """
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
USER_PUNCH 1
    -headings Calcite Dolomite CO3-2 pH SI_Calcite SI_Dolomite
    10 PUNCH EQUI("Calcite")
    20 PUNCH KIN("Dolomite")
    30 PUNCH MOL("CO3-2")
    40 PUNCH -LA("H+")
    50 PUNCH SI("Calcite")
    60 PUNCH SI("Dolomite")
END
"""

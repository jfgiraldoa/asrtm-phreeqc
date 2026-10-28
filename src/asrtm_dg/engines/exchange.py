"""PHREEQC coupling for the one-dimensional cation-exchange benchmark.

Provenance: copied from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/exchange_chemistry.py.
Snapshot/unit definitions now live in asrtm_dg.state / asrtm_dg.units.
"""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import numpy as np

from asrtm_dg.state import ExchangeChemistrySnapshot


EXCHANGE_COMPONENTS = ("Ca", "Cl", "Na", "K", "N")
EXCHANGE_POROSITY = 0.3
EXCHANGE_CAPACITY_MOL_PER_KGW = 1.1e-3


class CationExchangePhreeqcRM:
    """Stateful PHREEQC reaction module with one exchanger per grid cell."""

    def __init__(
        self,
        *,
        cells: int,
        database: str | Path,
        porosity: float = EXCHANGE_POROSITY,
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
                "PhreeqcRM is required for the cation-exchange run. Install the "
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

        # Solution totals are transported in mol/L. With RV=1/porosity L, each
        # reaction cell contains one litre of pore water. SetUnitsExchange(1)
        # therefore maps X=1.1e-3 to the one-kilogram-water basis of the paper.
        self._check(self._rm.SetUnitsSolution(2), "set aqueous units to mol/L")
        self._check(self._rm.SetUnitsExchange(1), "set exchanger units")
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
        self._rm.UseSolutionDensityVolume(False)

        self._check(
            self._rm.RunString(True, True, True, self._initial_phreeqc_input()),
            "define initial, inlet, and exchanger chemistry",
        )
        self._check(
            self._rm.RunString(True, False, False, self._selected_output_input()),
            "define molality output",
        )
        self._check(self._rm.SetSelectedOutputOn(True), "enable molality output")
        component_count = self._rm.FindComponents()
        if component_count <= 0:
            raise RuntimeError(self._error_message("find PHREEQC components"))
        self.components = tuple(str(value) for value in self._rm.GetComponents())
        missing = set(EXCHANGE_COMPONENTS).difference(self.components)
        if missing:
            raise RuntimeError(f"PHREEQC did not expose transported components: {missing}")

        # InitialPhreeqc2Module expects seven cell-sized blocks in this order:
        # solution, equilibrium phases, exchange, surface, gas, solid solution,
        # and kinetics.
        initial_conditions = np.full(7 * cells, -1, dtype=np.int32)
        initial_conditions[0 * cells : 1 * cells] = 10  # SOLUTION 10
        initial_conditions[2 * cells : 3 * cells] = 1   # EXCHANGE 1
        self._check(
            self._rm.InitialPhreeqc2Module(initial_conditions),
            "transfer initial solution and exchanger to reaction cells",
        )
        self._check(self._rm.SetTimeStep(0.0), "set zero initialization timestep")
        self._check(self._rm.SetTime(0.0), "set initial time")
        self._check(self._rm.RunCells(), "equilibrate initial exchange chemistry")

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
    def snapshot(self) -> ExchangeChemistrySnapshot:
        return self._snapshot

    def react(
        self,
        transported: Mapping[str, np.ndarray],
        *,
        time_step: float,
    ) -> ExchangeChemistrySnapshot:
        """Replace transported totals and equilibrate the exchange assemblage."""

        if time_step <= 0:
            raise ValueError("The chemistry time step must be positive")

        state = self._concentration_matrix()
        for name in EXCHANGE_COMPONENTS:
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
            state[self.components.index(name), :] = values

        self._check(
            self._rm.SetConcentrations(state.reshape(-1)),
            "transfer transported concentrations to PHREEQC",
        )
        self._check(self._rm.SetTimeStep(float(time_step)), "set reaction timestep")
        self._time += float(time_step)
        self._check(self._rm.SetTime(self._time), "set reaction time")
        self._check(self._rm.RunCells(), "run exchange reaction cells")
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

    def _read_snapshot(self) -> ExchangeChemistrySnapshot:
        matrix = self._concentration_matrix()
        self._check(
            self._rm.SetCurrentSelectedOutputUserNumber(1),
            "select exchange molality output",
        )
        headings = tuple(str(value) for value in self._rm.GetSelectedOutputHeadings())
        raw = np.asarray(self._rm.GetSelectedOutput(), dtype=np.float64)
        expected = len(headings) * self.cells
        if raw.size != expected:
            raise RuntimeError(
                f"PHREEQC returned {raw.size} molality values; expected {expected}"
            )
        columns = raw.reshape((len(headings), self.cells))
        selected = {name: columns[index, :].copy() for index, name in enumerate(headings)}
        return ExchangeChemistrySnapshot(
            concentrations={
                name: matrix[self.components.index(name), :].copy()
                for name in EXCHANGE_COMPONENTS
            },
            molalities={
                name: selected[f"{name}_molal"].copy()
                for name in EXCHANGE_COMPONENTS
            },
        )

    def _check(self, status: int, operation: str) -> None:
        if status < 0:
            raise RuntimeError(self._error_message(operation))

    def _error_message(self, operation: str) -> str:
        details = str(self._rm.GetErrorString()).strip()
        return f"Failed to {operation}: {details or 'unknown PhreeqcRM error'}"

    @staticmethod
    def _initial_phreeqc_input() -> str:
        return """
SOLUTION 0 Exchange benchmark inlet
    temp 25
    pH 7 charge
    pe 12.5
    units mol/kgw
    Na 0
    K 0
    N(5) 0
    Ca 0.6e-3
    Cl 1.2e-3

SOLUTION 10 Exchange benchmark initial pore water
    temp 25
    pH 7 charge
    pe 12.5
    units mol/kgw
    Na 1.0e-3
    K 0.2e-3
    N(5) 1.2e-3
    Ca 0
    Cl 0

EXCHANGE 1
    -equilibrate 10
    X 1.1e-3
END
"""

    @staticmethod
    def _selected_output_input() -> str:
        return """
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
USER_PUNCH 1
    -headings Ca_molal Cl_molal Na_molal K_molal N_molal
    10 PUNCH TOT("Ca"), TOT("Cl"), TOT("Na"), TOT("K"), TOT("N")
END
"""

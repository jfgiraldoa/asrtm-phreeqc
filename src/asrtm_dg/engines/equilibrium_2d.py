"""PHREEQC coupling for the 2D equilibrium calcite--dolomite showcase.

Provenance: copied from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/equilibrium_chemistry_2d.py.
Snapshot/unit definitions now live in asrtm_dg.state / asrtm_dg.units.
"""

from __future__ import annotations

from pathlib import Path
from typing import Mapping

import numpy as np

from asrtm_dg.geometry import ReactorVolumeBasis
from asrtm_dg.native_output import call_quietly_unless_failed
from asrtm_dg.state import EquilibriumChemistry2DSnapshot
from asrtm_dg.units import POROSITY_2D
from asrtm_dg.units import mineral_moles_per_kgw_to_bulk_mol_m3_2d  # noqa: F401  (re-exported)


COMPONENTS_2D = ("Ca", "C", "Cl", "Mg")
INITIAL_CALCITE_MOL_PER_L_WATER_2D = 2.14e-5
# Compatibility name retained for historical figure scripts/tests. The RM
# initialization option, not the SOLUTION molality units, sets mineral units.
INITIAL_CALCITE_MOL_PER_KGW_2D = INITIAL_CALCITE_MOL_PER_L_WATER_2D


class EquilibriumCalciteDolomite2DPhreeqcRM:
    """One equilibrium PHREEQC cell per Cartesian 2D chemistry cell.

    PHREEQC itself is dimension-independent; two-dimensional geometry is
    handled by the conservative transfer layer. Arrays in this adapter are
    flattened with x varying fastest, matching NumPy arrays shaped ``(ny,nx)``.
    """

    def __init__(
        self,
        *,
        shape: tuple[int, int],
        database: str | Path,
        porosity: float = POROSITY_2D,
        representative_volume_l: float | np.ndarray | None = None,
        threads: int = 1,
    ) -> None:
        if len(shape) != 2 or any(value <= 0 for value in shape):
            raise ValueError(
                "The chemistry shape must contain positive (ny, nx) values"
            )
        if not 0.0 < porosity <= 1.0:
            raise ValueError("Porosity must lie in (0, 1]")
        if threads < 1:
            raise ValueError("PHREEQCRM threads must be a positive integer")

        database_path = Path(database).resolve()
        if not database_path.is_file():
            raise FileNotFoundError(f"PHREEQC database not found: {database_path}")
        try:
            from phreeqcrm import PhreeqcRM
        except ImportError as exc:
            raise RuntimeError(
                "PhreeqcRM is required for the 2D reactive run. Install the "
                "conda-forge package in the active FEniCSx environment."
            ) from exc

        self.shape = (int(shape[0]), int(shape[1]))
        self.cells = self.shape[0] * self.shape[1]
        self.porosity = float(porosity)
        volume = np.asarray(
            1.0 / porosity if representative_volume_l is None else representative_volume_l,
            dtype=np.float64,
        )
        if volume.shape == self.shape:
            volume = volume.reshape(-1)
        self.volume_basis = ReactorVolumeBasis(
            np.full(self.cells, porosity), volume,
        )
        self.threads = int(threads)
        self.database = database_path
        self._time = 0.0
        self._rm = PhreeqcRM(self.cells, self.threads)

        self._check(self._rm.SetErrorHandlerMode(0), "set error-handler mode")
        self._check(self._rm.SetScreenOn(False), "disable PHREEQC screen output")
        self._check(self._rm.LoadDatabase(str(database_path)), "load database")
        self._check(self._rm.SetUnitsSolution(2), "set aqueous units to mol/L")
        # Option 1 is INPUT mol/L water; EQUI output remains mol/reactor.
        self._check(self._rm.SetUnitsPPassemblage(1), "set equilibrium-phase units")
        self._check(
            self._rm.SetPorosity(np.full(self.cells, porosity, dtype=np.float64)),
            "set porosity",
        )
        self._check(
            self._rm.SetSaturationUser(np.ones(self.cells, dtype=np.float64)),
            "set saturation",
        )
        self._check(
            self._rm.SetRepresentativeVolume(
                self.volume_basis.representative_volume_l
            ),
            "set representative volume",
        )
        self._rm.UseSolutionDensityVolume(False)

        self._check(
            self._rm.RunString(True, True, True, self._initial_phreeqc_input()),
            "define initial, inlet, and mineral chemistry",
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
        missing = set(COMPONENTS_2D).difference(self.components)
        if missing:
            raise RuntimeError(
                f"PHREEQC did not expose transported components: {missing}"
            )

        initial_conditions = np.full(7 * self.cells, -1, dtype=np.int32)
        initial_conditions[0 * self.cells : 1 * self.cells] = 10
        initial_conditions[1 * self.cells : 2 * self.cells] = 1
        self._check(
            self._rm.InitialPhreeqc2Module(initial_conditions),
            "transfer initial solution and equilibrium phases to reaction cells",
        )
        self._check(self._rm.SetTimeStep(0.0), "set zero initialization timestep")
        self._check(self._rm.SetTime(0.0), "set initial time")
        self._check(
            call_quietly_unless_failed(self._rm.RunCells),
            "equilibrate initial 2D chemistry",
        )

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
    def snapshot(self) -> EquilibriumChemistry2DSnapshot:
        return self._snapshot

    def react(
        self,
        transported: Mapping[str, np.ndarray],
        *,
        time_step: float,
    ) -> EquilibriumChemistry2DSnapshot:
        """Replace transported totals and equilibrate calcite and dolomite."""

        if time_step <= 0.0:
            raise ValueError("The chemistry time step must be positive")
        state = self._concentration_matrix()
        for name in COMPONENTS_2D:
            if name not in transported:
                raise KeyError(f"Missing transported PHREEQC component: {name}")
            values = np.asarray(transported[name], dtype=np.float64)
            if values.shape == self.shape:
                values = values.reshape(-1)
            if values.shape != (self.cells,):
                raise ValueError(
                    f"Component {name} has shape {values.shape}; expected "
                    f"{self.shape} or {(self.cells,)}"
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
        self._check(
            call_quietly_unless_failed(self._rm.RunCells),
            "run equilibrium reaction cells",
        )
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

    def _read_snapshot(self) -> EquilibriumChemistry2DSnapshot:
        matrix = self._concentration_matrix()
        self._check(
            self._rm.SetCurrentSelectedOutputUserNumber(1),
            "select 2D chemistry output",
        )
        headings = tuple(str(value) for value in self._rm.GetSelectedOutputHeadings())
        raw = np.asarray(self._rm.GetSelectedOutput(), dtype=np.float64)
        expected = len(headings) * self.cells
        if raw.size != expected:
            raise RuntimeError(
                f"PHREEQC returned {raw.size} selected-output values; expected {expected}"
            )
        columns = raw.reshape((len(headings), self.cells))
        selected = {
            name: columns[index, :].copy() for index, name in enumerate(headings)
        }

        def require(name: str) -> np.ndarray:
            if name not in selected:
                raise RuntimeError(
                    f"PHREEQC selected output is missing {name!r}; headings={headings}"
                )
            return selected[name]

        return EquilibriumChemistry2DSnapshot(
            concentrations={
                name: matrix[self.components.index(name), :].copy()
                for name in COMPONENTS_2D
            },
            molalities={name: require(f"{name}_molal") for name in COMPONENTS_2D},
            calcite=require("Calcite"),
            dolomite=require("Dolomite"),
            carbonate=require("CO3-2"),
            ph=require("pH"),
            saturation_index_calcite=require("SI_Calcite"),
            saturation_index_dolomite=require("SI_Dolomite"),
            aqueous_moles_per_reactor={
                name: require(f"{name}_mol_reactor") for name in COMPONENTS_2D
            },
            water_mass_kg=require("water_kg"),
            solution_volume_l=require("solution_volume_L"),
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
SOLUTION 0 2D calcite-dolomite inlet
    temp 25
    pH 7 charge
    pe 4
    units mol/kgw
    Ca 1e-10
    C 1e-10
    Cl 0.002
    Mg 0.001

SOLUTION 10 2D calcite-dolomite initial pore water
    temp 25
    pH 7 charge
    pe 4
    units mol/kgw
    Ca 1.22e-4
    C 1.22e-4
    Cl 1e-12
    Mg 1e-12

EQUILIBRIUM_PHASES 1
    Calcite 0 {INITIAL_CALCITE_MOL_PER_L_WATER_2D:.8e}
    Dolomite 0 0
END
"""

    @staticmethod
    def _selected_output_input() -> str:
        return """
SELECTED_OUTPUT 1
    -reset false
    -high_precision true
USER_PUNCH 1
    -headings Ca_molal C_molal Cl_molal Mg_molal Calcite Dolomite CO3-2 pH SI_Calcite SI_Dolomite Ca_mol_reactor C_mol_reactor Cl_mol_reactor Mg_mol_reactor water_kg solution_volume_L
    10 PUNCH TOT("Ca"), TOT("C"), TOT("Cl"), TOT("Mg")
    20 PUNCH EQUI("Calcite"), EQUI("Dolomite"), MOL("CO3-2")
    30 PUNCH -LA("H+"), SI("Calcite"), SI("Dolomite")
    40 PUNCH TOTMOLE("Ca"), TOTMOLE("C"), TOTMOLE("Cl"), TOTMOLE("Mg")
    50 PUNCH TOT("water"), SOLN_VOL
END
"""

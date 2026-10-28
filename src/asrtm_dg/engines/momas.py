"""Serial, dimension-independent MoMaS Easy PhreeqcRM adapter.

Signed T2 is reconstructed through H/O/charge bookkeeping, never as a negative
element concentration. SURFACE states remain resident between reaction calls.


Provenance: copied from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/momas/chemistry.py.
Snapshot/unit definitions now live in asrtm_dg.state / asrtm_dg.units.
"""
from __future__ import annotations

import hashlib
import gzip
from pathlib import Path
import tempfile

import numpy as np

from asrtm_dg.geometry import ReactorVolumeBasis
from asrtm_dg.native_output import call_quietly_unless_failed
from asrtm_dg.state import EasySnapshot

from .momas_model import EasyModel


def selected_output_text():
    names = ['X1','X2','X3','X4','S','C1','C2','C3','C4','C5','CS1','CS2','water_kg','oxygen_mol','H2','O2']
    expressions = ['MOL("[X1]")*(TOT("[X1]")>0)', 'MOL("H+")',
                   'MOL("[X3]-3")*(TOT("[X3]")>0)', 'MOL("[X4]H4+3")*(TOT("[X4]")>0)',
                   'MOL("SOH")+MOL("BOH")', 'MOL("OH-")',
                   'MOL("H[X3]-2")*(TOT("[X3]")>0)', 'MOL("[X4]H3+2")*(TOT("[X4]")>0)',
                   'MOL("[X4]3[X3]H8+2")*(TOT("[X3]")>0)*(TOT("[X4]")>0)',
                   'MOL("[X4][X3]3H8-2")*(TOT("[X3]")>0)*(TOT("[X4]")>0)',
                   'MOL("SOH[X3]H3")+MOL("BOH[X3]H3")',
                   'MOL("S2O2H[X4]H2")+MOL("B2O2H[X4]H2")',
                   'TOT("water")','TOTMOLE("O")','MOL("H2")','MOL("O2")']
    text = ('SELECTED_OUTPUT 1\n -reset false\n -high_precision true\nUSER_PUNCH 1\n'
            ' -headings '+' '.join(names)+'\n -start\n')
    for i,expression in enumerate(expressions):
        text += f' {10*(i+1)} PUNCH {expression}\n'
    return text+' -end\nEND\n'


class MomasEasyPhreeqcRM:
    def __init__(self, model: EasyModel, materials, *, representative_volume_l=1.,
                 concentration_scale=1e-6, initial_totals=None, zero_tolerance=0.):
        from phreeqcrm import PhreeqcRM
        self.model = model
        self.materials = tuple(materials)
        self.cells = len(self.materials)
        if not self.cells or any(m not in ('A','B','inlet') for m in self.materials):
            raise ValueError('Specify one A, B or inlet material per cell')
        self.scale = float(concentration_scale)
        self.zero_tolerance=float(zero_tolerance)
        if not np.isfinite(self.zero_tolerance) or not 0<=self.zero_tolerance<=1e-16:
            raise ValueError('Chemical zero tolerance must lie in 0..1e-16 benchmark concentration units')
        self.last_trace_zero_correction=0.
        self.last_trace_zero_cell_components=0
        self.database_text = model.database_text(self.scale)
        self.database_sha256 = hashlib.sha256(self.database_text.encode()).hexdigest()
        phi = np.array([1. if m == 'inlet' else model.spec['materials'][m]['phi'] for m in self.materials])
        self.volume_basis = ReactorVolumeBasis(phi, representative_volume_l)
        self.water_volume_l = self.volume_basis.water_volume_l
        self.site_total = np.array([0. if m == 'inlet' else model.spec['materials'][m]['TS'] for m in self.materials])
        self.rm = PhreeqcRM(self.cells,1)
        self._check(self.rm.SetErrorHandlerMode(0),'set error handling')
        self._check(self.rm.SetScreenOn(False),'disable screen output')
        with tempfile.TemporaryDirectory(prefix='phreeqnics-momas-') as directory:
            database = Path(directory)/'easy.dat'
            database.write_text(self.database_text)
            self._check(call_quietly_unless_failed(lambda: self.rm.LoadDatabase(str(database))), 'load generated database')
        for action,status in (
            ('set aqueous units',self.rm.SetUnitsSolution(2)),
            ('set surface units',self.rm.SetUnitsSurface(1)),
            ('set porosity',self.rm.SetPorosity(phi)),
            ('set volume',self.rm.SetRepresentativeVolume(self.volume_basis.representative_volume_l)),
            ('set saturation',self.rm.SetSaturationUser(np.ones(self.cells))),
            ('enable selected output',self.rm.SetSelectedOutputOn(True))):
            self._check(status,action)
        self.rm.UseSolutionDensityVolume(False)
        # Define worker SOLUTIONs directly: one kg reference solvent per litre
        # prescribed water. InitialPhreeqc2Module would rescale by PHREEQC's
        # calculated solution volume and change the benchmark site molality.
        text = 'KNOBS\n -iterations 200\n -convergence_tolerance 1e-12\n'+selected_output_text()
        for i,water in enumerate(self.water_volume_l):
            text += (f'SOLUTION {i}\n -units mol/kgw\n pH {-np.log10(self.scale*.1):.17g}\n pe 3\n'
                     f' [X1] {self.scale*.1:.17g}\n [X3] {self.scale*1e-12:.17g}\n'
                     f' [X4] {self.scale*.1:.17g}\n -water {water:.17g}\nEND\n')
        self._run_string(text, initial=True)
        count = self.rm.FindComponents()
        self.components = tuple(str(v) for v in self.rm.GetComponents())
        if count != len(self.components) or not {'H2O','H','O','Charge','[X1]','[X3]','[X4]'}.issubset(self.components):
            raise RuntimeError(f'Unexpected native basis: {self.components}')
        self.component_index = {name:i for i,name in enumerate(self.components)}
        self._check(self.rm.SetTimeStep(0.),'set equilibrium time step')
        self._check(call_quietly_unless_failed(self.rm.RunCells),'solve reference solvent')
        oxygen = self._selected()[:,13]
        totals = self._validate_totals(model.chemistry['initial_total'] if initial_totals is None else initial_totals)
        text = ''
        for i,(t,m,water,o) in enumerate(zip(totals,self.materials,self.water_volume_l,oxygen,strict=True)):
            factor = self.scale*water
            text += (f'SOLUTION_MODIFY {i}\n -total_o {o:.17g}\n'
                     f' -total_h {2*o+factor*(t[1]+4*t[3]):.17g}\n'
                     f' -cb {factor*(t[1]-3*t[2]+3*t[3]):.17g}\n -totals\n'
                     f' [X1] {factor*t[0]:.17g}\n [X3] {factor*t[2]:.17g}\n [X4] {factor*t[3]:.17g}\n')
            if m != 'inlet':
                site = 'SOH' if m == 'A' else 'BOH'
                text += f'SURFACE {i}\n -no_edl\n {site} {factor*self.site_total[i]:.17g} 1 1\n'
            text += 'END\n'
        self._run_string(text)
        self._check(call_quietly_unless_failed(self.rm.RunCells),'equilibrate initial totals and surfaces')
        self.snapshot = self._read_snapshot()
        self.last_site_anchor_correction = 0.

    def _check(self,status,action):
        if status != 0:
            raise RuntimeError(f'PhreeqcRM MoMaS {action}: {status}; {self.rm.GetErrorString()}')

    def _run_string(self,text,initial=False):
        self._check(call_quietly_unless_failed(lambda: self.rm.RunString(True,initial,initial,text)), 'apply chemistry input')

    def _validate_totals(self, values):
        array = np.asarray(values,dtype=float)
        if array.shape == (4,):
            array = np.broadcast_to(array,(self.cells,4)).copy()
        if array.shape != (self.cells,4) or not np.all(np.isfinite(array)) or np.any(array[:,[0,2,3]]<0):
            raise ValueError('Require (cells,4) finite totals; only T2 may be negative')
        return array

    def _selected(self):
        self._check(self.rm.SetCurrentSelectedOutputUserNumber(1),'select species output')
        rows = self.rm.GetSelectedOutputRowCount()
        columns = self.rm.GetSelectedOutputColumnCount()
        if rows != self.cells:
            raise RuntimeError('Selected output does not match chemistry cell count')
        return np.asarray(self.rm.GetSelectedOutput(),dtype=float).reshape(columns,rows).T.copy()

    def _read_snapshot(self):
        values = self._selected()
        water = values[:,12]
        factor = water/(self.scale*self.water_volume_l)
        primary = values[:,:5]*factor[:,None]
        aq = values[:,5:10]*factor[:,None]
        surface = values[:,10:12]*factor[:,None]
        no_sites = self.site_total == 0
        primary[no_sites,4] = 0.
        surface[no_sites] = 0.
        surface[primary[:,2]==0,0] = 0.
        surface[primary[:,3]==0,1] = 0.
        a = np.asarray(self.model.chemistry['aqueous_stoichiometry'])
        b = np.asarray(self.model.chemistry['surface_stoichiometry'])
        mobile = primary[:,:4]+aq@a[:,:4]
        fixed = surface@b[:,:4]
        sites = primary[:,4]+surface@b[:,4]
        spectators = values[:,14:16]*water[:,None]/self.water_volume_l[:,None]
        return EasySnapshot(primary,aq,surface,mobile,fixed,sites,water,spectators)

    def _anchor_resident_sites(self):
        """Impose prescribed TS without rescaling the resident sorbed components.

        PHREEQC persists rounded elemental totals after each solve. Reusing the
        resulting S/B total indefinitely accumulates a small numerical drift.
        Reset only the known immobile site inventory and its OH bookkeeping;
        CS1/CS2 amounts, hence all four benchmark fixed components, are retained.
        This is a declared invariant correction, not a relaxed conservation gate.
        """
        error = float(np.max(np.abs(self.snapshot.sites-self.site_total)))
        if error > 1e-8:
            raise RuntimeError(f'Resident site state is already invalid: defect={error:.17g}')
        self.last_site_anchor_correction = error
        text = ''
        for i,material in enumerate(self.materials):
            if material == 'inlet':
                continue
            element = 'S' if material == 'A' else 'B'
            factor = self.scale*self.water_volume_l[i]
            sites = factor*self.site_total[i]
            cs1,cs2 = factor*self.snapshot.surface[i]
            # SOH[X3]H3 has H=4 per CS1; S2O2H[X4]H2 has H=3 per CS2.
            # H_surface = TS + 3 CS1 + CS2; O_surface = TS; charge=0.
            text += (f'SURFACE_MODIFY {i}\n -component {element}OH\n'
                     f' -charge_balance 0\n -totals\n {element} {sites:.17g}\n'
                     f' O {sites:.17g}\n H {sites+3*cs1+cs2:.17g}\n'
                     f' [X3] {cs1:.17g}\n [X4] {cs2:.17g}\nEND\n')
        if text:
            self._run_string(text)

    def react(self, transported_mobile):
        mobile = self._validate_totals(transported_mobile).copy()
        # An explicitly opted-in machine-scale zero avoids ill-conditioned
        # native balances for trace positive inventories in otherwise absent
        # components. Never alter the signed basis or resident surface amounts.
        positive=mobile[:,[0,2,3]]
        trace=(positive>0)&(positive<self.zero_tolerance)
        self.last_trace_zero_correction=float(np.max(np.where(trace,positive,0.)))
        self.last_trace_zero_cell_components=int(trace.sum())
        positive[trace]=0.
        mobile[:,[0,2,3]]=positive
        self._anchor_resident_sites()
        native = np.asarray(self.rm.GetConcentrations(),dtype=float).reshape(len(self.components),self.cells).copy()
        j = self.component_index
        native[j['[X1]']] = self.scale*mobile[:,0]
        native[j['[X3]']] = self.scale*mobile[:,2]
        native[j['[X4]']] = self.scale*mobile[:,3]
        native[j['Charge']] = self.scale*(mobile[:,1]-3*mobile[:,2]+3*mobile[:,3])
        native[j['H']] = self.scale*(mobile[:,1]+4*mobile[:,3])+2*native[j['O']]
        self._check(self.rm.SetConcentrations(native.reshape(-1).tolist()),'set transported native inventories')
        self._check(call_quietly_unless_failed(self.rm.RunCells),'react transported inventories with resident surfaces')
        self.snapshot = self._read_snapshot()
        return self.snapshot

    def close(self):
        self.rm = None

    def dump_state(self,path):
        path=Path(path).resolve()
        self._check(self.rm.SetDumpFileName(str(path)),'set state dump path')
        self._check(self.rm.DumpModule(True,False),'dump complete native state')

    def restore_state(self,path):
        data=Path(path).read_bytes()
        # PhreeqcRM builds with zlib emit compressed RAW even when a caller
        # chooses a filename without a .gz suffix.
        self._run_string((gzip.decompress(data) if data[:2]==b'\x1f\x8b' else data).decode())
        self._check(call_quietly_unless_failed(self.rm.RunCells),'restore native surface and solution state')
        self.snapshot=self._read_snapshot()
        return self.snapshot

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self.close()

"""MoMaS Easy algebra and generated artificial PHREEQC database.

Benchmark parameters are supplied by the case's single spec.json. This module
does not import FEniCSx or PhreeqcRM and does not change existing chemistry.

Provenance: copied unchanged from asrtm-phreeqc-public @ a152b91, src/asrtm_phreeqc/momas/model.py.
"""
from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class EasyModel:
    spec: dict

    def __post_init__(self):
        c = self.spec['chemistry']
        expected_a = [[0,-1,0,0,0],[0,1,1,0,0],[0,-1,0,1,0],
                      [0,-4,1,3,0],[0,4,3,1,0]]
        expected_s = [[0,3,1,0,1],[0,-3,0,1,2]]
        if (c['aqueous_stoichiometry'] != expected_a
                or c['surface_stoichiometry'] != expected_s
                or c['primary_order'] != ['X1','X2','X3','X4','S']):
            raise ValueError('This adapter implements only the MoMaS Easy basis of Table 4')
        for key in ('aqueous_constants','surface_constants'):
            k = np.asarray(c[key], dtype=float)
            if not np.all(np.isfinite(k)) or np.any(k <= 0):
                raise ValueError('Equilibrium constants must be positive and finite')
        if self.spec.get('porosity_evolves') or self.spec.get('flow_feedback'):
            raise ValueError('MoMaS Easy uses fixed porosity and flow')

    @classmethod
    def read(cls, path: str | Path):
        return cls(json.loads(Path(path).read_text()))

    @property
    def chemistry(self):
        return self.spec['chemistry']

    def evaluate(self, primary):
        x = np.atleast_2d(np.asarray(primary, dtype=float))
        if x.shape[1] != 5 or not np.all(np.isfinite(x)) or np.any(x < 0) or np.any(x[:,1] <= 0):
            raise ValueError('Require nonnegative finite X1/X3/X4/S and positive X2')
        a = np.asarray(self.chemistry['aqueous_stoichiometry'], dtype=float)
        b = np.asarray(self.chemistry['surface_stoichiometry'], dtype=float)
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            aq = np.asarray(self.chemistry['aqueous_constants'])*np.prod(x[:,None,:]**a,axis=2)
            surface = np.asarray(self.chemistry['surface_constants'])*np.prod(x[:,None,:]**b,axis=2)
        mobile = x[:,:4]+aq@a[:,:4]
        fixed = surface@b[:,:4]
        sites = x[:,4]+surface@b[:,4]
        return aq, surface, mobile, fixed, sites

    def database_text(self, scale: float) -> str:
        if not np.isfinite(scale) or not 1e-8 <= scale <= 1e-4:
            raise ValueError('Concentration scale must be within 1e-8..1e-4 mol/kg reference water; other scales require a new chemistry gate')
        logc = np.log10(scale)
        # H2/O2 definitions are required by PHREEQC even for this artificial
        # network. Their amounts are diagnosed separately as spectator leakage.
        text = '''# Generated MoMaS Easy database; see case REFERENCE.md.
SOLUTION_MASTER_SPECIES
H H+ -1 H 1.008
H(0) H2 0 H
H(1) H+ -1 0
E e- 0 0 1.008
O H2O 0 O 16
O(0) O2 0 O
O(-2) H2O 0 0
[X1] [X1] 0 1 1
[X3] [X3]-3 0 1 1
[X4] [X4]H4+3 0 1 1
SOLUTION_SPECIES
H+ = H+
 log_k 0
 -gamma 1e12 0
e- = e-
 log_k 0
H2O = H2O
 log_k 0
2H+ + 2e- = H2
 log_k -3.15
2H2O = O2 + 4H+ + 4e-
 log_k -86.08
[X1] = [X1]
 log_k 0
 -gamma 1e12 0
[X3]-3 = [X3]-3
 log_k 0
 -gamma 1e12 0
[X4]H4+3 = [X4]H4+3
 log_k 0
 -gamma 1e12 0
'''
        reactions = ['H2O = OH- + H+ + H2O',
                     'H+ + [X3]-3 = H[X3]-2',
                     '[X4]H4+3 = [X4]H3+2 + H+',
                     '3[X4]H4+3 + [X3]-3 = [X4]3[X3]H8+2 + 4H+',
                     '[X4]H4+3 + 3[X3]-3 + 4H+ = [X4][X3]3H8-2']
        a = np.asarray(self.chemistry['aqueous_stoichiometry'])
        logs = np.log10(self.chemistry['aqueous_constants'])+(1-a.sum(axis=1))*logc
        for i,(reaction,logk) in enumerate(zip(reactions,logs,strict=True)):
            text += reaction+'\n'
            if i == 0:
                # Water appears on both sides to remove its activity from Kw,
                # following the published PHREEQC translation.
                text += ' -no_check\n'
            text += f' log_k {logk:.17g}\n -gamma 1e12 0\n'
        ks = self.chemistry['surface_constants']
        for site,material in (('S','A'),('B','B')):
            ts = float(self.spec['materials'][material]['TS'])
            monodentate = np.log10(ks[0])-4*logc
            bidentate = np.log10(2*ts*ks[1])+2*logc
            text += (f'SURFACE_MASTER_SPECIES\n{site} {site}OH\nSURFACE_SPECIES\n'
                     f'{site}OH = {site}OH\n log_k 0\n'
                     f'{site}OH + [X3]-3 + 3H+ = {site}OH[X3]H3\n log_k {monodentate:.17g}\n'
                     f'2{site}OH + [X4]H4+3 = {site}2O2H[X4]H2 + 3H+\n log_k {bidentate:.17g}\n')
        return text+'END\n'

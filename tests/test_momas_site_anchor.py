"""Copied from asrtm-phreeqc-public @ a152b91 (imports adapted; statements split for ruff).

Prescribed-site projection must retain sorbed components and reject bad states."""
from types import SimpleNamespace
import unittest
import numpy as np
from asrtm_dg.engines.momas import MomasEasyPhreeqcRM

class SiteAnchorTests(unittest.TestCase):
    def adapter(self):
        chemistry=object.__new__(MomasEasyPhreeqcRM)
        chemistry.materials=('A','B','inlet')
        chemistry.scale=1e-6
        chemistry.water_volume_l=np.array([2.,3.,4.])
        chemistry.site_total=np.array([1.,10.,0.])
        chemistry.snapshot=SimpleNamespace(sites=np.array([1.+1e-10,10.-1e-10,0.]),
            surface=np.array([[.2,.1],[.3,.2],[0.,0.]]))
        chemistry.inputs=[]
        chemistry._run_string=chemistry.inputs.append
        return chemistry

    def test_anchor_keeps_sorbed_amounts_and_consistent_oh(self):
        chemistry=self.adapter()
        before=chemistry.snapshot.surface.copy()
        chemistry._anchor_resident_sites()
        text=chemistry.inputs[0]
        self.assertNotIn('SURFACE_MODIFY 2',text)
        for i,element in [(0,'S'),(1,'B')]:
            block=text.split(f'SURFACE_MODIFY {i}\n')[1].split('END')[0]
            totals=dict((line.split()[0],float(line.split()[1])) for line in block.split('-totals\n')[1].splitlines() if line.strip())
            factor=chemistry.scale*chemistry.water_volume_l[i]
            cs1,cs2=before[i]*factor
            self.assertAlmostEqual(totals[element],factor*chemistry.site_total[i])
            self.assertEqual(totals['O'],totals[element])
            self.assertAlmostEqual(totals['H'],totals[element]+3*cs1+cs2)
            self.assertAlmostEqual(totals['[X3]'],cs1)
            self.assertAlmostEqual(totals['[X4]'],cs2)
        np.testing.assert_array_equal(chemistry.snapshot.surface,before)

    def test_invalid_site_state_is_rejected_before_correction(self):
        chemistry=self.adapter()
        chemistry.snapshot.sites[0]=1.001
        with self.assertRaisesRegex(RuntimeError,'already invalid'):
            chemistry._anchor_resident_sites()
        self.assertEqual(chemistry.inputs,[])

if __name__=='__main__':
    unittest.main()

"""Selection and pairing checks with scalar fixtures and no file creation."""
from itertools import product
from unittest import TestCase
from unittest.mock import patch

from v7 import cases, report
from v7.workflow import ENERGY


class DecisionTests(TestCase):
    def setUp(self):
        self.cfg, self.rules = cases.load()
        self.fine, self.data = [], {'energy':[], 'spectrum':[], 'mesh_convergence':[]}
        for case in cases.matrix(self.cfg,['P18']):
            if case.b not in (0.,.7):
                continue
            self.fine.append(dict(**case.fields(), rw_m=case.rw, passed=True, bn_max_t=.04,
                                  phi_mwb=98., j_width_mm=42., d_min=-1.5))
            for bc,closure,n,p in product(('slip','tied'),('std','eff'),range(1,5),('even','odd')):
                row = dict.fromkeys(ENERGY,0.)
                row.update(id=case.key, wall_bc=bc, closure=closure, n=n, parity=p,
                           version='fixture', focus=bool(case.b), n_fem=32, passed=True,
                           k_asym=0., w_asym=0., residual=1e-11, sol_inertia_share=.12,
                           lambda0=-1., rayleigh=-1., sum_energy=-1., curl_energy=-1.,
                           gamma_tau=1., second_checked=bool(case.b and n==4 and closure=='std'),
                           has_second=False, roots_below_minus_001=1)
                self.data['energy'].append(row.copy())
                self.data['spectrum'].append(row)
                if case.b and closure=='std':
                    for m in self.cfg['linear']['refine']:
                        self.data['mesh_convergence'].append(dict(row,n_fem=m,numerical_ok=True))

    def summarize(self):
        with (patch.object(report,'fine_rows',return_value=self.fine),
              patch.object(report,'_read',side_effect=self.data.__getitem__),
              patch.object(report.st,'code_id',return_value='fixture')):
            return report.summarize(self.cfg,self.rules)

    def test_same_wall_and_mesh(self):
        rows, pairs, selected = self.summarize()
        self.assertIn('P18',selected)
        self.assertEqual(len(pairs),64)
        self.assertTrue(all(r['delta_gamma_tau']==0 for r in pairs))
        self.data['mesh_convergence'].pop()
        rows, _, selected = self.summarize()
        self.assertFalse(selected)
        self.assertIn('mesh_pending',rows[-1]['reasons'])
        self.fine[0]['rw_m'] += .01
        rows, _, _ = self.summarize()
        self.assertIn('no_matched_Hill',rows[-1]['reasons'])

    def test_filtered_run_and_missing_energy(self):
        self.data['spectrum'].pop()
        with self.assertRaisesRegex(ValueError,'sector mismatch'):
            self.summarize()
        self.data['energy'].pop()
        rows, _, selected = self.summarize()
        self.assertIn('incomplete_spectrum',rows[-1]['reasons'])
        self.assertFalse(selected)

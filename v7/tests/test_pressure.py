import unittest
import numpy as np

from v7.pressure import HillLaw, SmoothSOLLaw, NP, NB, PB, DP


class PressureTests(unittest.TestCase):
    def test_integrated_ramp(self):
        for b in (.5, .6, .7, .8):
            law = SmoothSOLLaw(b)
            x = np.linspace(-1.5, 1, 1001)
            s = law.slope(x)
            self.assertTrue(np.all((s >= 0) & (s <= 1)))
            self.assertAlmostEqual(law.sep_ratio, .1 + .9 * 3*b/16)
            np.testing.assert_allclose(law.density([-b, 1]), [NB, NP])
            np.testing.assert_allclose(law.pressure([-b, 1]), [PB, PB+DP])
            self.assertGreater(law.density(-b/2), NB)
            h = 1.e-6
            for F, dF in ((law.value, law.slope), (law.slope, law.curvature)):
                np.testing.assert_allclose((F(x+h)-F(x-h))/(2*h), dF(x), atol=4e-6)
            for fun in (law.value, law.slope, law.curvature):
                for edge in (-b, 0., b):
                    self.assertLess(abs(fun(edge-1e-9)-fun(edge+1e-9)), 2.e-8)

    def test_hill_and_invalid_b(self):
        np.testing.assert_array_equal(HillLaw().slope([-1, 0, 1]), [0, 0, 1])
        for bad in (-1, 0, 1, np.nan):
            with self.assertRaises(ValueError):
                SmoothSOLLaw(bad)

from io import BytesIO
import unittest
import numpy as np

from v7.cases import load, gs_reasons
from v7.diagnostics import (diagnose, discrete_operator, exchange_tables,
                            exchange, gs_residual, wall_guard)
from v7.equilibrium import solve, encode_npz, load_npz, EquilibriumError
from v7.pressure import HillLaw, RS
from v7.tests.fixtures import hill, smooth


class EquilibriumTests(unittest.TestCase):
    def test_hill_reference_and_wall_branch(self):
        g = hill()
        self.assertAlmostEqual(g.rs, RS, delta=2.e-7)
        self.assertAlmostEqual(2000*np.pi*RS**2*g.K*g.M, 97.79322, delta=.1)
        np.testing.assert_allclose(exchange(g), g.criterion(256,.002), atol=2.e-8)
        nat = solve(.46, 1.5, HillLaw(), 80, 'natural')
        self.assertAlmostEqual(nat.rw, .521894377, delta=2.e-4)
        self.assertEqual(nat.A, 0.)
        self.assertLess(abs(nat.rs-RS), 1.e-6)
        off = solve(.46, 1.5, HillLaw(), 80, 'fixed_unshaped')
        self.assertAlmostEqual(off.rs, .361283, delta=.0002)
        self.assertGreater(abs(off.rs-RS), .03)

    def test_sol_residual_and_exchange(self):
        g = smooth()
        self.assertLess(abs(gs_residual(g)).max(), 1e-6)
        signed = g.j*g.F/g.M
        sol = (signed < 0) & (signed > -g.law.b)
        self.assertTrue(np.any(sol[:, g.z > g.E]))
        self.assertGreater(g.S[sol].max(), .1)
        table, edge = exchange_tables(g)
        self.assertEqual(table.shape, (97, 5))
        self.assertTrue(np.isfinite(edge).all())
        u, _, geometry, pressure, D = table.T
        np.testing.assert_allclose(D, geometry - pressure)
        self.assertGreater(abs(D-(geometry-.6/(u+1/9))).max(), .1)
        record = diagnose(g)
        self.assertIsNotNone(record['force_sol'])
        self.assertGreater(record['j_width_mm'], 0)
        grid = g.x*RS >= g.rw-.020
        self.assertGreaterEqual(wall_guard(g)+1.e-10, np.max(signed[grid]))
        # Explicitly corrupt only the end region of the wall, not the midplane.
        class EndBump:
            def __getattr__(self, key):
                return getattr(g, key)

            def spl(self, x, z):
                v = g.spl(x,z)
                v[-1,-1] = 1.
                return v
        self.assertGreater(wall_guard(EndBump()), 0.)
        with self.assertRaises(EquilibriumError):
            g.err = 1.e-2
            g.finish('fixed_shaped')

    def test_harmonic_and_bad_body_source(self):
        g = hill()
        self.assertLess(np.max(abs(discrete_operator(g, g.H))), 1.e-7)
        bad = np.broadcast_to(np.cos(np.pi*g.z/g.L), g.H.shape)
        self.assertGreater(np.max(abs(discrete_operator(g, bad))), 1.)
        g.H = bad
        self.assertGreater(diagnose(g)['shape_residual'], load()[1]['gs']['shape_residual'])

    def test_compact_roundtrip(self):
        g = smooth()
        data = encode_npz(g)
        self.assertLess(len(data), 1_000_000)
        loaded = load_npz(BytesIO(data))
        np.testing.assert_array_equal(loaded.F, g.F)
        np.testing.assert_allclose(loaded.H, g.H, atol=1e-10)
        self.assertAlmostEqual(loaded.K, g.K, places=10)
        self.assertLess(abs(gs_residual(loaded)).max(), 1.e-6)

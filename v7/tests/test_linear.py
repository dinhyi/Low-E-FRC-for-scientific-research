"""T3. In-memory regressions for the Exp 22 bridge and its wall constraints."""
from contextlib import redirect_stdout
from io import StringIO
import unittest
from unittest.mock import Mock, patch

import numpy as np

from v7.legacy import bind, module
from v7.linear import V7Equilibrium, _principal, iter_modes
from v7.pressure import DP, MP, NB
from v7.tests.fixtures import hill, smooth


class TestLinear(unittest.TestCase):
    def test_waveguide(self):
        validate = module("validate")
        # Intercept the original CSV sink, retaining all twelve dispersion tests.
        table = Mock()
        with redirect_stdout(StringIO()):
            bind(validate.dispersion, table=table)()
        table.assert_called_once()
        path, rows = table.call_args.args
        self.assertEqual(path, "guide.csv")
        self.assertEqual(len(rows), 12)
        for row in rows:
            self.assertLess(row["rel_error"], .01)
            self.assertGreater(row["projected_power"], .95)
            self.assertEqual(row["negatives"], 0)

    def test_exp22_principal_roots(self):
        # Exp 22 results/mesh.csv:11,27. m16, q=6, n=1 odd, Gamma=5/3.
        for name, nr, target in (("Hill", 16, .9933555564659026),
                                 ("Tube", 10, .8030272561495738)):
            with self.subTest(name=name):
                with patch("sys.dont_write_bytecode", True):
                    eq = module("equilibria").get(name)
                grid = module("fem").Grid(eq, nr, 16, q=6).assemble(1, "odd", 5/3)
                row, _ = _principal(grid, "slip")
                self.assertAlmostEqual(row["gamma_tau"], target, delta=1e-7)
                self.assertAlmostEqual(row["lambda0"], row["curl_energy"], delta=1e-8)

    def test_tied_reconstruction_and_variational_order(self):
        eq = V7Equilibrium(hill())
        grid = module("fem").Grid(eq, 7, 12, q=6)
        slip, free = _principal(grid.assemble(1, "odd", 5/3), "slip")
        self.assertTrue(np.all(free.x[-1, :, 0] == 0))
        self.assertGreater(np.linalg.norm(free.x[-1, :, 1:]), 1e-10)
        tied, fixed = _principal(grid.assemble(1, "odd", 5/3), "tied")
        self.assertLess(tied["dof"], slip["dof"])
        self.assertGreaterEqual(tied["lambda0"], slip["lambda0"] - 1e-8)
        self.assertTrue(np.all(grid.k[-1] == -1))
        self.assertTrue(np.all(fixed.x[-1] == 0))
        z = np.linspace(-eq.L, eq.L, 61)
        np.testing.assert_allclose(fixed.eval(eq.rc, z)[:3], 0., atol=1e-12)
        self.assertAlmostEqual(tied["sum_energy"], tied["curl_energy"], delta=1e-8)

    def test_sol_fields_and_frozen_inertia_counterexample(self):
        g = smooth()
        eq = V7Equilibrium(g)
        r = np.linspace(g.rs + .0001, eq.rc, 64)
        u = eq.flux(r, 0.)
        b = eq.fields(r, 0.)
        np.testing.assert_allclose(b["u"], u, atol=1e-14)
        np.testing.assert_allclose(b["p"], g.law.pressure(u), rtol=1e-13)
        np.testing.assert_allclose(b["rho"], MP * g.law.density(u), rtol=1e-13)
        np.testing.assert_allclose(b["jp"], -r * DP * g.law.slope(u) / eq.psi0,
                                   rtol=1e-11, atol=1e-6)
        self.assertTrue(np.any((u < 0) & (b["jp"] < 0) & (b["rho"] > MP * NB)))
        self.assertEqual(b["jp"][-1], 0.)
        self.assertTrue(np.all(eq.currents(r, 0., b)["jext"] == 0))

        grid = module("fem").Grid(eq, 7, 12, q=6)
        full, _ = _principal(grid.assemble(1, "odd", 5/3), "slip")
        self.assertTrue(0 < full["sol_inertia_share"] < 1)
        x, mass = grid.x, grid.K
        # Deliberately reproduce the archived u<=0 constant-density shortcut.
        # Keep B, p, Jp and all boundary and quadrature choices fixed.
        grid.b["rho"] = np.where(grid.b["u"] <= 0, MP * NB, grid.b["rho"])
        grid.assemble(1, "odd", 5/3)
        self.assertGreater(x @ ((mass - grid.K) @ x), 1e-9)
        frozen = grid.solve(count=1)
        self.assertGreater(frozen["gamma_tau"], full["gamma_tau"] + 1e-9)

    def test_streamed_sector_and_optional_second_root(self):
        rows = list(iter_modes(smooth(), "tied", 12, "std", modes=(4,), secondary=True))
        self.assertEqual([(r["n"], r["parity"]) for r in rows], [(4, "even"), (4, "odd")])
        for row in rows:
            self.assertTrue(row["second_checked"])
            self.assertEqual(row["has_second"], row["roots_below_minus_001"] >= 2)
            if row["has_second"]:
                self.assertLess(row["lambda1"], -.01)
                self.assertLess(row["second_residual"], 1e-7)
            self.assertAlmostEqual(row["fpsi"] + row["fpar"] + row["fphi"], 1.)
            self.assertTrue(all(isinstance(v, (float, int, str)) for v in row.values()))

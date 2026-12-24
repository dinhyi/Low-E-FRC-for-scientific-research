"""Fast V7-SW regressions. No test creates a result file or runs WarpX."""
from dataclasses import fields
from io import BytesIO
import unittest

import numpy as np
from scipy.sparse.linalg import norm

from v7 import baselines, ivp, verify25
from v7.campaign_types import ModeData
from v7.legacy import module
from v7.linear import V7Equilibrium, _principal
from v7.pressure import MU0


class TestIVP(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = baselines.load_baseline("V7-SW")
        cls.eq = V7Equilibrium(cls.g)

    def system(self, n=4, parity="even", wall="tied"):
        return ivp.setup(self.eq, n, parity, wall, nr=4, nz=6)

    def test_q2_mass_and_first_half_step(self):
        x, w, value, deriv = ivp.basis(4, self.eq.rc)
        nodes = np.linspace(0, self.eq.rc, 9)
        np.testing.assert_allclose(value @ nodes**2, x**2, atol=1e-15)
        np.testing.assert_allclose(deriv @ nodes**2, 2*x, atol=1e-14)
        self.assertAlmostEqual(w.sum(), self.eq.rc)
        s = self.system()
        dof = len(s.v0)
        self.assertEqual(s.derivative.shape, (4*6*36*4, dof))
        self.assertEqual(s.momentum.shape, (dof, 4*6*36*4))
        self.assertLess(norm(s.mass-s.mass.T), 1e-14*norm(s.mass))
        self.assertAlmostEqual(s.norm(s.v0), 1.)
        self.assertAlmostEqual(s.tau_s, self.eq.tau, delta=1e-18)
        step = ivp.Leapfrog(s, 1/320)
        np.testing.assert_array_equal(step.bp, 0.)
        step.advance(1)
        np.testing.assert_allclose(step.bp, (s.derivative @ s.v0)/640, atol=1e-14)
        np.testing.assert_allclose(s.mass @ (step.velocity - s.v0),
                                   (s.momentum @ step.bp)/320, atol=1e-16)

    def test_smooth_transition(self):
        g, eq = self.g, self.eq
        r = g.rs + np.array([-.001, 0., .001])
        z = np.zeros_like(r)
        *_, jp, rho, p = ivp._fields(g, r, z, eq.bc)
        b = eq.fields(r, z)
        self.assertLess(b["u"][-1], 0.)
        self.assertGreater(rho[-1], .1)
        self.assertLess(jp[-1], 0.)
        self.assertAlmostEqual(rho[1], .218125, places=9)
        np.testing.assert_allclose(jp, b["jp"] * MU0*g.rs/eq.bc, rtol=1e-12)
        np.testing.assert_allclose(p, b["p"] * MU0/eq.bc**2, rtol=1e-12)
        np.testing.assert_allclose(rho, b["rho"]/eq.rho_peak, rtol=1e-12)

    def test_periodic_parity_axis_and_wall(self):
        # Reflection about both endpoints constrains exactly the odd traces.
        # Check the evolved fields and all columns of the lift (including corners).
        for n in range(1, 5):
            for parity in ("even", "odd"):
                for wall in ("tied", "slip"):
                    with self.subTest(n=n, parity=parity, wall=wall):
                        s = self.system(n, parity, wall)
                        step = ivp.Leapfrog(s, 1/320)
                        step.advance(12)
                        v = s.nodal(step.velocity)
                        self.assertTrue(np.isfinite(v).all())
                        fixed = (np.asarray(s.lift.sum(axis=1)) == 0).reshape(v.shape)
                        odd = 2 if parity == "even" else slice(2)
                        self.assertTrue(fixed[:, [0, -1], odd].all())
                        np.testing.assert_array_equal(v[:, [0, -1], odd], 0.)
                        self.assertTrue(fixed[-1, :, 0].all())
                        if wall == "tied":
                            np.testing.assert_array_equal(v[-1], 0.)
                        else:
                            self.assertFalse(fixed[-1, 1:-1, 1:].any())
                        if n == 1:
                            np.testing.assert_array_equal(v[0, :, 0], v[0, :, 1])
                            np.testing.assert_array_equal(v[0, :, 2], 0.)
                            self.assertFalse(fixed[0, 1:-1, 0].any())
                        else:
                            np.testing.assert_array_equal(v[0], 0.)

    def test_coarse_growth_and_independent_operators(self):
        for n, parity in ((1, "odd"), (4, "even")):
            with self.subTest(n=n, parity=parity):
                s = self.system(n, parity)
                result = ivp.integrate(s, 1/160, 12.)
                self.assertTrue(np.isfinite(result.gamma_tau))
                # No reference root or vector exists during integration or fitting.
                grid = module("fem").Grid(self.eq, 4, 6, q=6).assemble(n, parity, 5/3)
                row, mode = _principal(grid, "tied")
                self.assertLess(abs(result.gamma_tau/row["gamma_tau"] - 1), .01)
                self.assertGreater(verify25.mass_overlap(s, result.velocity, grid.x), .99)
                np.testing.assert_allclose(s.nodal(grid.x), mode.x, atol=1e-14)
                self.assertLess(norm(s.mass-grid.K), 1e-12*norm(grid.K))
                # Only the energy of the unsymmetrized force is the FEM form.
                force = s.momentum @ s.derivative
                self.assertLess(norm((force + force.T)/2 + grid.W), 1e-11*norm(grid.W))
                self.assertGreater(norm(force-force.T), 1e-12*norm(grid.W))

    def test_continuation(self):
        s = self.system()
        history = ivp.run_ivp(s, end=.4)
        self.assertEqual(len(history), 2)
        for early, late in zip(*history):
            self.assertEqual(late.steps, 2*early.steps)
            expected = ivp.integrate(s, early.dt_tau, .8)
            np.testing.assert_array_equal(late.velocity, expected.velocity)
            self.assertEqual(expected.fits, late.fits)

    def test_odd_leg_phase_and_off_plane_sign(self):
        compare = module("compare")
        grid = module("fem").Grid(self.eq, 4, 6, q=6).assemble(1, "odd", 5/3)
        _, mode = _principal(grid, "tied")
        geom, sample = compare.geometry(self.eq), compare.direct(mode)
        mid = compare.summarize(sample, geom, odd=True)[1]
        roots = verify25._intersections(self.eq, compare.LEVELS)
        rows = list(verify25._leg_rows(mode, sample, geom, mid, roots))
        self.assertEqual(len(rows), 12)
        for center, left, right in zip(rows[::3], rows[1::3], rows[2::3]):
            self.assertIsNone(center["phase_deg"])
            self.assertEqual(center["status"], "symmetry_node")
            if center["u"] == .8:
                for side in (left, right):
                    self.assertEqual(side["status"], "no_intersection")
                    self.assertIsNone(side["phase_deg"])
            else:
                for key in ("X_in", "X_out"):
                    self.assertAlmostEqual(left[key], -right[key], places=13)
                for key in ("r_in", "r_out"):
                    self.assertAlmostEqual(self.eq.flux(right[key], .25), center["u"], places=9)

    def test_mode_roundtrip(self):
        s = self.system()
        mode = ModeData(4, "even", "tied", "std", 4, 6, .9, .9/(self.eq.tau*1e6),
                        self.eq.tau*1e6, self.eq.rc, self.eq.L, s.v0,
                        baselines.get_metadata("V7-SW")["sha256"])
        buf = BytesIO()
        verify25.save_mode(buf, mode)
        buf.seek(0)
        actual = verify25.load_mode(buf)
        for field in fields(ModeData):
            np.testing.assert_array_equal(getattr(actual, field.name), getattr(mode, field.name))

    def test_acceptance_boundaries(self):
        fem = dict(w_asym=0., k_asym=0., residual=0., direct_error=0., curvature_rel=0.)
        self.assertTrue(verify25._fem_gate(fem))
        for k, limit in zip(fem, (1e-12, 1e-12, 1e-7, 1e-8, .02)):
            self.assertFalse(verify25._fem_gate({**fem, k: limit}))
        run = dict(fem_rel=.01, dt_rel=.001, window_rel=.005, velocity_overlap=.99)
        self.assertTrue(verify25._ivp_gate(run))
        for key, limit in run.items():
            bad = np.nextafter(limit, 0. if key == "velocity_overlap" else np.inf)
            self.assertFalse(verify25._ivp_gate({**run, key: bad}))


if __name__ == "__main__":
    unittest.main()

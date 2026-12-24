"""Synthetic observation and response checks. No solver runs or output files."""
from io import BytesIO
import unittest

import numpy as np

from v7 import harmonics as h


class Harmonics(unittest.TestCase):
    def test_complex_orders_and_nyquist(self):
        phi = np.arange(128)*np.pi/64
        a = np.array([1+2j, 3-4j, -.2j, -.1+3j])
        v = 2*np.real(a @ np.exp(1j*np.outer(np.arange(1, 5), phi))) + (-1.)**np.arange(128)
        v = np.tile(v, (1, 2, 1))
        w = np.ones(2)/2
        f = h.coefficients(v, w)
        np.testing.assert_allclose(f[0, 0, 1:5], a, atol=1e-13, rtol=0)
        p = h.spectrum(v, "N", w)
        self.assertAlmostEqual(p["total"][-1], 1.)
        np.testing.assert_allclose(p["even"][1:5], 2*abs(a)**2, rtol=1e-13)
        self.assertFalse(p["odd"].any())

    def test_parity_and_overlap_bound(self):
        rng = np.random.default_rng(27)
        w = np.array([1., 2., 4., 4., 2., 1.])
        for field, signs in dict(B=[-1, -1, 1], E=[1, 1, -1], N=[1]).items():
            a = rng.normal(size=(len(signs), 6, 8, 2)) @ np.array([1, 1j])
            even, odd = h.parity(a, field)
            np.testing.assert_allclose(even + odd, a, atol=1e-15)
            np.testing.assert_array_equal(even, even[:, ::-1]*np.array(signs)[:, None, None])
            np.testing.assert_array_equal(odd, -odd[:, ::-1]*np.array(signs)[:, None, None])
            p = h.parity_power(a, field, w)
            np.testing.assert_allclose(p["even"] + p["odd"], p["total"], rtol=1e-12)
            if field == "B":
                for template, target in ((even[..., 1], "even"), (odd[..., 1], "odd")):
                    r = h.magnetic_overlap(template, 1j*a[..., 1], w, target)
                    self.assertLessEqual(r["C_abs"]**2, r["parity_fraction"] + 1e-12)
                    self.assertAlmostEqual(r["restricted"], 1.)
                    self.assertGreater(r["C_imag"], 0.)
                    self.assertIsNone(h.magnetic_overlap(template, 0*template, w, target)["C_abs"])
                with self.assertRaises(ArithmeticError):
                    h.magnetic_overlap(odd[..., 1], odd[..., 1], w, "even")
        self.assertFalse(h.spectrum(np.zeros((1, 6, 128)), "N", w)["total"].any())

    def test_cartesian_eb_and_cubic(self):
        shape = (16, 16, 20)
        x = np.arange(16)-7.5
        mask = x[:, None]**2 + x**2 < 36
        cart = np.ones((3, *shape))
        cart[1:] = 0.
        cart[:, ~mask] = 1e9
        sm = h.smooth(cart, mask, 25)
        np.testing.assert_allclose(sm[0, mask], 1., atol=1e-14)
        self.assertEqual(sm[1:].max(), 0.)
        q = h.Quadrature.mirrored(shape, .01, [.02], [.015], np.array([.0002]))
        f = h.coefficients(q.samples(sm), q.w)
        np.testing.assert_allclose(f[:, 0, 1], [.5, .5j, 0], atol=1e-13)
        core = h.Quadrature.core((128, 128, 160))
        self.assertEqual(len(core.w), 64*32)
        self.assertLess(abs(core.w.sum() / (2*.4**3/3) - 1), .001)

    def test_half_difference_and_phase(self):
        s = np.arange(5)[:, None, None] * np.array([[[1+1j, 2-3j]]])
        r = h.response(3+.002*s, 5-.002*s, .002)
        np.testing.assert_allclose(r, s, atol=1e-12)
        z = h.overlap(r[-1], -1j*r[-1], np.ones(2))
        self.assertAlmostEqual(-np.angle(z, deg=True)/4, 22.5)
        self.assertAlmostEqual((1j*z).real, 1.)

    def test_slow_branch_and_linear_limit(self):
        t = np.arange(13)*.2
        y = 1.5*h.sinh_curve(t, .4148)
        self.assertGreater(h.log_fit(t, y, 1.2)["slope"]/.4148 - 1, .2)
        fit = h.fit_sinh(t, y)
        self.assertTrue(fit["resolved"])
        self.assertLess(abs(fit["gamma"]/.4148-1), 1e-4)
        self.assertLess(fit["variation"], 1e-5)
        self.assertLess(fit["residual"], 1e-7)
        self.assertGreater(fit["reduction"], .999)
        self.assertFalse(h.fit_sinh(t, 3*t)["resolved"])
        self.assertFalse(h.fit_sinh(t, 0*t)["resolved"])

    def test_q2_template_parity_at_all_widths(self):
        from types import SimpleNamespace
        from v7.campaign_types import ModeData
        from v7.legacy import module

        def fields(r, z):
            return dict(br=0*r, bz=np.ones_like(z), brr=0*r, brz=0*r, bzr=0*r, bzz=0*r)

        eq = SimpleNamespace(periodic=True, rc=.06, L=.08, fields=fields,
                             flux=lambda r, z: (.05**2-r*r-z*z))
        shape = (16, 16, 16)
        q = h.Quadrature.cylinder(eq, shape)
        active = np.hypot(*(np.ogrid[-7.5:8, -7.5:8])) < 6
        for n, target in [(1, "odd"), (4, "even")]:
            k = module("fem").constraints(n, target, 3, 4, True)
            k[-1] = -1
            x = np.random.default_rng(n).normal(size=len(np.unique(k))-1)
            buf = BytesIO()
            np.savez_compressed(buf, n=n, parity=target, wall_bc="tied", closure="std",
                                nr=3, nz=4, gamma_tau=.5, gamma_us=.5, tau_us=1.,
                                rw_m=eq.rc, lz_m=eq.L, baseline_sha="demo", x=x)
            buf.seek(0)
            mode = h.load_mode(buf)
            self.assertIsInstance(mode, ModeData)
            templates = h.templates(mode, eq, active, {"cylinder": q})
            self.assertEqual(len(templates), 3)
            for a in templates.values():
                stats = h.magnetic_overlap(a, a, q.w, target)
                self.assertAlmostEqual(stats["C_abs"], 1.)
                self.assertAlmostEqual(stats["parity_fraction"], 1.)

    def test_thirteen_job_reduction_and_gram_preservation(self):
        from types import SimpleNamespace
        from v7 import report25_26 as report
        # The standalone Windows Conda interpreter may not be shell-activated.
        # Scope its own LAPACK DLL search directory to this QR test.
        import os
        from pathlib import Path
        import sys
        libs = Path(sys.prefix) / "Library" / "bin"
        if os.name == "nt" and libs.is_dir():
            from unittest.mock import patch
            self.enterContext(patch.dict(os.environ, PATH=str(libs) + os.pathsep + os.environ["PATH"]))

        rng = np.random.default_rng(3)
        w = np.r_[np.arange(32, 0, -1), np.arange(1, 33)]*.001
        shape = (3, len(w), 8)
        raw = rng.normal(size=shape) + 1j*rng.normal(size=shape)
        template = np.zeros_like(raw)
        e, o = h.parity(raw, "B")
        template[..., 0] = o[..., 0]
        template[..., 1:4] = e[..., 1:4]
        initial = rng.normal(size=(13, *shape)) * (1-2j)
        frames = []
        for time in report.TIME:
            change = {k: time*raw*.01 for k in report.CASES}
            for key, (p, m, n, eps) in report.PAIRS.items():
                wave = eps*h.sinh_curve(time, .5)*template[..., n-1]
                if key == "S":
                    wave *= -1j
                change[p][..., n-1] += wave
                change[m][..., n-1] -= wave
            frame = report._coordinates(np.stack(list(change.values())), initial, template, w, "B")
            self.assertAlmostEqual(np.vdot(frame[1, ..., 3], frame[2, ..., 3]),
                                   h.inner(change["C0"][..., 3], change["C1"][..., 3], w))
            frames.append(frame)
        coords = np.stack(frames)
        data = {case: coords[:, i] for i, case in enumerate(report.CASES, 1)}
        modes = {i: SimpleNamespace(gamma_us=.5) for i in report.TARGET}
        rows, sums, overlap, checks = report._channel(data, coords[:, 0], "B", modes, {}, "cylinder", 50)
        self.assertEqual((len(rows), len(sums), len(overlap)), (78, 6, 78))
        for k in ("rotation", "linearity", "sinh_agreement", "log_agreement"):
            self.assertTrue(checks[k], k)
        for k in ("detection", "parity", "structure", "growth_identified"):
            self.assertTrue(all(checks[k].values()), k)
        self.assertAlmostEqual(sums[0]["gamma"], .5, places=5)
        data["C3"], data["C4"] = data["C4"], data["C3"]
        bad = report._channel(data, coords[:, 0], "B", modes, {}, "cylinder", 50)[-1]
        self.assertTrue(bad["overlap"])
        self.assertFalse(bad["rotation"])
        self.assertFalse(bad["fixed_alignment"])

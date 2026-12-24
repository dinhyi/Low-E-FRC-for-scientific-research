"""In-memory V7-SW regressions for solenoidal seeds and the PEC7_DRIFT ABI."""
from contextlib import contextmanager
from dataclasses import asdict, replace
from io import BytesIO
from itertools import product
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import unittest

import numpy as np

from v7.baselines import get_metadata, load_baseline
from v7.campaign_types import ModeData, SeedSpec
from v7.loading import (PEC14, Grid, _draw, _field_differences, _pack_drift, _render_inputs,
                        _unpack_moments, _write_blocks, build_small_box)
from v7.perturb import (angular_phase_error, audit_velocity, eval_seed, fit_constrained_seed,
                        particle_drift, shift_proper_velocity, wall_taper)
from v7.pressure import RS


def synthetic_mode(g, n, parity):
    """Known smooth Q2 samples of (A, D, W), independent of the fitter."""
    nr, nz = 8, 10
    L = g.L * RS
    r, z = np.ix_(np.linspace(0, g.rw, 2*nr+1), np.linspace(0, L, 2*nz+1))
    x, t = r/RS, (r/g.rw)**2
    s, c = np.sin(np.pi*z/L), np.cos(np.pi*z/L)
    a, w, wz = (s, c, -np.pi/L*s) if parity == "odd" else (c, s, np.pi/L*c)
    P = (1-t)**3
    A = x**(n-1)*P*a
    W = x**n*P*w
    D = A + (-6*x**(n-1)*t*(1-t)**2*a + r*x**n*P*wz)/n
    return ModeData(n, parity, "tied", "std", nr, nz, 0., 0., 1.1800912331,
                    g.rw, L, np.stack((A, D, W), axis=-1),
                    get_metadata("V7-SW")["sha256"])


class PerturbTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = load_baseline("V7-SW")
        cls.cases = []
        for n in (4, 3, 2, 1):
            p = "odd" if n == 1 else "even"
            seed = SeedSpec(f"M{n}p", n, p, "analytical", .002, 1, alpha_deg=17.)
            cls.cases.append((seed, None))
            fit = fit_constrained_seed(cls.g, synthetic_mode(cls.g, n, p),
                                       n_r_basis=5, n_z_harmonics=3)
            frozen = json.loads(json.dumps(fit, allow_nan=False))
            cls.cases.append((replace(seed, kind="mode_informed"), frozen))

    def test_reduced_mode_and_combined_seed_json(self):
        # verify25 stores tied free DOFs and combines M1 and M2 in one file.
        from v7.legacy import module
        from v7.linear import V7Equilibrium
        from v7.loading import _read_seed

        mode = synthetic_mode(self.g, 1, "odd")
        k = module("fem").constraints(1, "odd", mode.nr, mode.nz, True)
        k[-1] = -1
        _, first = np.unique(k, return_index=True)
        reduced = replace(mode, x=mode.x.ravel()[first[1:]])
        fit = fit_constrained_seed(V7Equilibrium(self.g), reduced, 5, 3)
        seed, full = self.cases[-1]
        np.testing.assert_allclose(fit["coefficients"], full["coefficients"], atol=1.e-11)
        spec = replace(seed, fit_path="seeds.json")
        bundle = {"M1": fit, "M2": self.cases[-3][1]}
        with patch.object(Path, "read_text", side_effect=[json.dumps(asdict(spec)),
                                                         json.dumps(bundle)]), \
                patch.object(Path, "is_file", return_value=True):
            actual, selected = _read_seed(Path("memory/seed.json"))
        self.assertEqual(actual, spec)
        self.assertEqual(selected, fit)
        point = (.1, .2, .3)
        np.testing.assert_array_equal(eval_seed(self.g, spec, *point, bundle),
                                      eval_seed(self.g, spec, *point, fit))
        with self.assertRaises(ValueError):
            eval_seed(self.g, spec, *point, bundle["M2"])

    def test_cartesian_divergence_including_taper(self):
        # Differentiate the final Cartesian velocity independently of A, D, W.
        r = np.array([.075, .171, .259, .317, self.g.rw-.031])
        phi = np.array([.1, .3, 1.2, -.4, .59])
        xyz = np.array([r*np.cos(phi), r*np.sin(phi), [.17, -.23, .064, .11, .25]])
        h = 2.e-6
        for seed, table in self.cases:
            with self.subTest(seed=seed):
                if table is not None:
                    self.assertGreater(table["mass_overlap"], .98)
                    self.assertLess(abs(table["kin_z_error"]), .03)
                    self.assertLess(table["divergence_max"], 1.e-6)
                def v(point):
                    return eval_seed(self.g, seed, *point, fit_table=table)
                div = np.zeros_like(r)
                for k, step in enumerate(h*np.eye(3)[:, :, None]):
                    div += (v(xyz-2*step)[k] - 8*v(xyz-step)[k]
                            + 8*v(xyz+step)[k] - v(xyz+2*step)[k])/(12*h)
                self.assertGreater(np.max(np.abs(v(xyz))), .001)
                np.testing.assert_allclose(div, 0., atol=2.e-7)

    def test_parity_and_wall(self):
        rw = self.g.rw
        np.testing.assert_allclose(wall_taper(np.array([rw-.05, rw-.03, rw-.01, rw]), rw),
                                   [1., .5, 0., 0.], atol=2.e-14, rtol=0)
        for seed, table in self.cases:
            with self.subTest(seed=seed):
                def v(x, y, z):
                    return np.array(eval_seed(self.g, seed, x, y, z, fit_table=table))
                sign = 1 if seed.parity == "even" else -1
                np.testing.assert_allclose(v(.21, -.12, -.19),
                                           sign*np.array([1, 1, -1])*v(.21, -.12, .19),
                                           rtol=0., atol=2.e-14)
                np.testing.assert_array_equal(v(rw, 0., .12), 0.)

    def test_rotated_odd_axis_limit(self):
        z = .21
        for seed, table in self.cases:
            if seed.n != 1:
                continue
            with self.subTest(kind=seed.kind):
                def v(x, y):
                    return np.array(eval_seed(self.g, seed, x, y, z, fit_table=table))
                alpha = np.deg2rad(seed.alpha_deg)
                A0 = (.1*np.sin(np.pi*z/(RS*self.g.L)) if table is None else
                      eval_seed(self.g, replace(seed, alpha_deg=0.), 0., 0., z, table)[0])
                self.assertGreater(abs(A0), .01)
                center = v(0., 0.)
                np.testing.assert_allclose(center, [A0*np.cos(alpha), A0*np.sin(alpha), 0.],
                                           atol=1.e-14)
                for angle in (0., np.pi/2, -2.4):
                    x, y = 1.e-6*np.cos(angle), 1.e-6*np.sin(angle)
                    np.testing.assert_allclose(v(x, y)[:2], center[:2], rtol=0., atol=1.e-9)
                    self.assertLess(abs(v(x, y)[2]), 1.e-5)
                    self.assertAlmostEqual(v(x, y)[2], -v(-x, -y)[2], delta=1.e-14)

    def test_analytical_cutoff_and_orientation(self):
        g = self.g
        for n in (2, 3, 4):
            seed = SeedSpec("control", n, "even", "analytical", .002, 1, 22.5)
            alpha = np.deg2rad(seed.alpha_deg)
            r, z = .27, .06
            u = (r/RS)**2*g.spl.ev(r/RS, z/RS)/g.M
            A = (r/RS)**(n-1)*u**3
            c, s = np.cos(alpha), np.sin(alpha)
            np.testing.assert_allclose(eval_seed(g, seed, r*c, r*s, z),
                                       [A*c, A*s, 0.], atol=1.e-14)
            # The perturbation vanishes in the SOL while the signed law remains intact.
            np.testing.assert_array_equal(eval_seed(g, seed, RS+.01, 0., z), 0.)
            np.testing.assert_array_equal(eval_seed(g, seed, 0., 0., z), 0.)
        zero = SeedSpec("C0", 0, "even", "zero", 0., 0)
        np.testing.assert_array_equal(eval_seed(g, zero, r, 0., z), 0.)

    def test_particle_normalization_and_odd_phase(self):
        # Reflection symmetry makes the transversely projected z sum vanish.
        axes = tuple((np.arange(12)-5.5)*.06 for _ in range(3))
        x, y, z = np.ix_(*axes)
        r = np.hypot(x, y)
        g = self.g
        closed = g.spl.ev(r/RS, abs(z)/RS) > 0
        weight = (1 + 3*r**2 + z**2)*(r < .46)
        seed = SeedSpec("M1m", 1, "odd", "analytical", .002, -1, 12.)
        dv, stats = particle_drift(g, seed, axes, weight)
        star = np.stack(eval_seed(g, seed, x, y, z), axis=-1)
        norm = np.sqrt(weight[closed].sum()/np.sum(weight[..., None]*star**2))
        va = RS / (get_metadata("V7-SW")["equilibrium_2d"]["tau_us"]*1.e-6)
        self.assertAlmostEqual(stats["va_m_s"]/va, 1., delta=1.e-10)
        self.assertAlmostEqual(stats["C_F"]/norm, 1., delta=1.e-13)
        energy = weight*np.sum(dv**2, axis=-1)
        target = seed.epsilon*va
        self.assertAlmostEqual(np.sqrt(energy.sum()/weight[closed].sum())/target,
                               1., delta=1.e-10)
        self.assertAlmostEqual(stats["rms_m_s"]/target, 1., delta=1.e-10)
        self.assertAlmostEqual(stats["sol_energy_fraction"],
                               energy[~closed].sum()/energy.sum(), delta=1.e-13)
        np.testing.assert_allclose(dv[weight > 0], -norm*target*star[weight > 0],
                                   atol=1.e-10, rtol=1.e-10)
        np.testing.assert_allclose(dv[..., :2].sum(axis=2), 0., atol=1.e-10)
        self.assertAlmostEqual(angular_phase_error(g, seed, axes, weight, dv),
                               0., delta=1.e-8)
        rotated = replace(seed, alpha_deg=seed.alpha_deg+7.5)
        recovered, _ = particle_drift(g, rotated, axes, weight)
        self.assertAlmostEqual(angular_phase_error(g, seed, axes, weight, recovered),
                               7.5, delta=1.e-8)

    def test_relativistic_shift(self):
        c = 299792458.
        u = np.array([[.25*c, 2.e5, -.0], [-.13*c, .16*c, .45*c]])
        u = np.stack((u, -u), axis=1)
        dv = np.array([512., -177., 403.])
        def physical(a):
            return a / np.sqrt(1 + np.sum((a/c)**2, axis=-1, keepdims=True))
        shifted = shift_proper_velocity(u, dv)
        np.testing.assert_allclose(physical(shifted), physical(u)+dv, rtol=3.e-15, atol=1.e-10)
        np.testing.assert_allclose(physical(shifted).mean(axis=1),
                                   np.broadcast_to(dv, (2, 3)), atol=1.e-7, rtol=0.)
        mixed = shift_proper_velocity(u, np.array([[0., 0., 0.], dv])[:, None])
        np.testing.assert_array_equal(mixed[0].view("u8"), u[0].view("u8"))
        np.testing.assert_array_equal(mixed[1], shifted[1])
        for bad in ([c, 0., 0.], [2*c, 0., 0.], [0., np.nan, 0.]):
            with self.assertRaises(ValueError):
                shift_proper_velocity(np.zeros(3), np.array(bad))

    def test_abi_readback(self):
        state = build_small_box(self.g, shape=(4, 6, 8))
        sites = state.sites.copy()
        sites[0, 0, 0] = 0.
        legacy = _draw(sites, np.random.default_rng(17), state.grid.dx)
        dv = np.arange(3*sites.size, dtype=float).reshape(*sites.shape, 3)
        dv[0, 0, 0] = 0.
        records = _pack_drift(legacy, dv)
        fields = np.array(state.B + state.E + state.J_ext, dtype="<f8")
        payload = fields.tobytes() + records.astype("<f8", copy=False).tobytes()
        shape = state.grid.shape
        self.assertEqual(len(payload), 1096*np.prod(shape))
        self.assertEqual(1096*np.prod(PEC14.shape), 2_873_098_240)
        data = np.frombuffer(payload, dtype="<f8", offset=fields.nbytes).reshape(*shape, 8, 16)
        np.testing.assert_array_equal(data[..., :13], legacy)
        self.assertEqual(data[0, 0, 0, 0, 0], 0.)
        # Decode via the C++ site bits, independent of the packing transpose.
        for site in range(8):
            sl = np.s_[site//4::2, (site//2)%2::2, site%2::2]
            np.testing.assert_array_equal(data[..., site, 13:], dv[sl])
            np.testing.assert_array_equal(data[..., site, 0], sites[sl]*state.grid.dx**3/64)

    def test_eight_block_streams(self):
        """Exercise the writer on a box smaller than its production slab width."""
        state = build_small_box(self.g, shape=(4, 6, 8))
        state.sites[0, 1, 2] = 0.
        dv = np.arange(state.sites.size*3, dtype=float).reshape(*state.sites.shape, 3)
        dv[0, 1, 2] = 0.
        buf = {}

        @contextmanager
        def stream(path, mode):
            f = buf.setdefault(path.name, BytesIO())
            f.seek(0, 2 if mode == "ab" else 0)
            yield f

        def stat(path):
            return SimpleNamespace(st_size=len(buf[path.name].getvalue()))

        def encode(loader, drift=None):
            buf.clear()
            with patch.object(Path, "open", stream), patch.object(Path, "stat", stat):
                hashes = _write_blocks(state, Path("memory"), loader=loader, drift=drift)
            self.assertEqual(len(hashes), 8)
            return {name: f.getvalue() for name, f in buf.items()}

        old = encode("pec7")
        new = encode("pec7_drift", dv)
        half = tuple(n//2 for n in state.grid.shape)
        cells = int(np.prod(half))
        offset = 9*8*cells
        for idx in product(range(2), repeat=3):
            name = "block_%d%d%d.bin" % idx
            self.assertEqual(len(new[name]), 1096*cells)
            self.assertEqual(new[name][:offset], old[name][:offset])
            rec = np.frombuffer(new[name], "<f8", offset=offset).reshape(*half, 8, 16)
            self.assertEqual(rec[..., :13].tobytes(), old[name][offset:])
            for s in range(8):
                sl = tuple(slice(2*i*n+bit, 2*(i+1)*n, 2)
                           for i, n, bit in zip(idx, half, (s//4, s//2 % 2, s % 2)))
                np.testing.assert_array_equal(rec[..., s, 13:], dv[sl])

    def test_active_site_velocity_audit(self):
        grid = Grid((6, 8, 10), .08)
        weights = np.ones(grid.site_shape)
        weights[::3, 1::4, ::2] = 0.
        axes = grid.axes(True)
        raw = _draw(weights, np.random.default_rng(17), grid.dx)
        for spec, table in [(SeedSpec("C0", 0, "even", "zero", 0., 0), None),
                            *self.cases[-2:]]:
            dv, _ = particle_drift(self.g, spec, axes, weights, table)
            block = _pack_drift(raw, dv)
            active = block[block[..., 0] > 0]
            thermal = active[:, 1:13].reshape(-1, 4, 3)
            signed = np.stack((thermal, -thermal), axis=2).reshape(-1, 8, 3)
            shift = active[:, None, 13:]
            shifted = shift_proper_velocity(signed, shift)

            def physical(u):
                return u/np.sqrt(1.+np.sum((u/299792458.)**2, axis=-1, keepdims=True))

            def trace(v):
                return np.sum(v*v, axis=-1).mean(axis=1)
            v = physical(shifted)
            moments = np.column_stack((v.mean(axis=1), trace(v-shift), trace(physical(signed))))
            w, vel, thermal_error = _unpack_moments(block, moments)
            np.testing.assert_array_equal(w, weights*grid.dx**3/64)
            self.assertLess(thermal_error, 1.e-10)
            audit = audit_velocity(self.g, spec, axes, w, vel, table)
            self.assertLess(audit["velocity_error_m_s"], 1.e-6)
            self.assertLess(audit["rms_rel"], .001)
            self.assertLess(abs(audit["phase_error_deg"]), .5)
            with self.assertRaises(ValueError):
                _unpack_moments(block, moments[:-1])
        vel[1, 1, 1, 2] += 1.e-4
        bad = audit_velocity(self.g, spec, axes, w, vel, table)
        self.assertGreater(bad["velocity_error_m_s"], 1.e-6)

    def test_c0_field_comparison(self):
        ref = {key: np.array([0., 2.]) for key in ("rho", "Bx", "By", "Bz")}
        field = dict(ref, By=np.array([3.e-12, 2.]))
        diff = _field_differences(field, ref)
        self.assertEqual(diff["rho"], 0.)
        self.assertGreater(diff["By"], 1.e-12)
        with self.assertRaises(ValueError):
            _field_differences(dict(field, rho=np.array([np.nan, 2.])), ref)

    def test_diagnostics(self):
        rw = self.g.rw
        self.assertIn("snapshots.fields_to_plot = rho Bz\n", _render_inputs(PEC14, rw, "zero"))
        self.assertIn("0:800:20", _render_inputs(PEC14, rw, "gate"))
        self.assertIn("0:0:1,3200:8000:1600", _render_inputs(PEC14, rw, "long"))
        zero = _render_inputs(PEC14, rw, "zero", loader="pec7_drift")
        self.assertIn("snapshots.fields_to_plot = rho Bx By Bz Ex Ey Ez\n", zero)
        for loader, steps, stride in (("pec7_drift", 4800, 400), ("pec14", 16000, 500)):
            text = _render_inputs(PEC14, rw, "long", loader=loader, nsteps=steps,
                                  snap_stride=stride, monitor_stride=100)
            self.assertIn(f"max_step = {steps}\n", text)
            self.assertIn(f"snapshots.intervals = 0:{steps}:{stride}\n", text)
            self.assertIn(f"monitor.intervals = 0:{steps}:100\n", text)


if __name__ == "__main__":
    unittest.main()

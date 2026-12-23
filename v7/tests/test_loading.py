"""T4. In-memory test fixtures use real GS and independent TSC operators."""
from dataclasses import replace
from itertools import product
import unittest
from unittest.mock import patch

import numpy as np

from v7.legacy import module
from v7.loading import (build, build_small_box, check_external_current,
                        verify_density, verify_warpx)
from v7.pressure import NB, RS
from v7.tests.fixtures import smooth


def cell_average(a):
    return sum(np.roll(a, ijk, (0, 1, 2)) for ijk in product((0, -1), repeat=3))/8


class LoadingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = smooth()

    def test_preflight_guards_both_arrays_before_sampling(self):
        with patch.dict("os.environ", {"SLURM_JOB_ID": ""}):
            for opt_in in (False, True):
                with self.assertRaises(PermissionError):
                    build(None, (128, 128, 160), .01, allow_large=opt_in)
            with self.assertRaises(PermissionError):
                build_small_box(None, (8, 8, 18))  # doubled z would exceed 32
        # Nothing reaches a large allocator even if a storage rule regresses.
        with patch("v7.loading._sample", side_effect=AssertionError), \
                patch("v7.loading.guard_3d", side_effect=[None, MemoryError]) as guard:
            with self.assertRaises(MemoryError):
                build(self.g, (128, 128, 160), .01)
            self.assertEqual([c.args[0] for c in guard.call_args_list],
                             [(128, 128, 160), (256, 256, 320)])
            self.assertFalse(any(c.kwargs["allow_large"] for c in guard.call_args_list))

    def test_tsc_and_three_layers(self):
        tsc = module("load14")
        op = module("tsc").independent
        rng = np.random.default_rng(17)
        for shape in ((8, 8, 8), (8, 10, 12)):
            with self.subTest(shape=shape):
                # E03 selftest, three separate rectangular-axis pseudoinverses.
                rhs = rng.normal(size=shape)
                matrices = [op(n).toarray() for n in shape]
                inverse = [a.T @ np.linalg.inv(a@a.T) for a in matrices]
                expected = np.einsum("ai,bj,ck,ijk->abc", *inverse, rhs, optimize=True)
                sites = tsc.correction(rhs)
                np.testing.assert_allclose(sites, expected, atol=1e-11, rtol=1e-12)
                np.testing.assert_allclose(tsc.deposit(sites), rhs, atol=1e-13, rtol=0)
                state = build_small_box(self.g, shape)
                self.assertIsNone(state.errors["tsc_to_warpx"])
                self.assertTrue(np.all(state.sites > 0))
                simulated = cell_average(state.n_tsc)
                errors = verify_density(self.g, state, simulated)
                self.assertLess(max(errors.values()), 1e-10)
                self.assertEqual(state.n_gs.shape, shape)
                # Discrete div(curl(A)) vanishes even on rectangular wrap seams.
                div_h = sum(np.roll(v, -1, i)-v for i, v in enumerate(state.B))
                self.assertLess(float(abs(div_h).max()), 1e-12*max(abs(v).max() for v in state.B))
                self.assertGreater(float(state.n_gs[tuple(n//2 for n in shape)]), NB)
                simulated[-1, 1, 3] += .01*NB
                with self.assertRaisesRegex(ValueError, "WarpX"):
                    verify_warpx(state.n_tsc, simulated)

    def test_truncation_in_either_raw_layer(self):
        state = build_small_box(self.g)
        for sites, attr, message in ((False, "n_gs", "gs_nodes"),
                                     (True, "n_sites_raw", "gs_sites")):
            with self.subTest(layer=attr):
                x, y, z = state.grid.axes(sites)
                r = np.hypot(x[:, None], y)[:, :, None]
                u = (r/RS)**2 * self.g.spl.ev(r/RS, abs(z)/RS)/self.g.M
                a = getattr(state, attr).copy()
                sol = (u < 0) & (a > NB)
                self.assertTrue(sol.any())
                a[sol] = NB
                # Even a perfect corrected deposit must not hide this mismatch.
                with self.assertRaisesRegex(ValueError, message):
                    verify_density(self.g, replace(state, **{attr: a}))

    def test_wrong_deposit_and_double_counted_sol(self):
        state = build_small_box(self.g)
        wrong = state.n_tsc.copy()
        wrong[1, 1, 1] *= 1.1
        with self.assertRaisesRegex(ValueError, "GS to TSC"):
            verify_density(self.g, replace(state, n_tsc=wrong))
        check_external_current(state.J_ext, state.grid.shape)
        j = [a.copy() for a in state.J_ext]
        j[1][5, 4, 4] = 1e5
        with self.assertRaisesRegex(ValueError, "J_ext"):
            verify_density(self.g, replace(state, J_ext=tuple(j)))


if __name__ == "__main__":
    unittest.main()

"""In-memory regression checks for Exp 26."""
import unittest
import numpy as np

from v7 import analysis25_26 as a


class Lifetime(unittest.TestCase):
    def test_crossings(self):
        t = [0., 1., 2., 3., 4.]
        r = a.crossing(t, [0, 5, 20, 3, 15], "B4_25", 10, "log")
        self.assertAlmostEqual(r["estimate_us"], 1.5)
        self.assertAlmostEqual(r["linear_us"], 1+1/3)
        self.assertEqual((r["hits"], r["first_observed_us"]), (2, 2))
        self.assertFalse(r["right_censored"])
        r = a.crossing(t, [0, .5, 2.5, 3, 4], "flux_loss", 1, "linear")
        self.assertAlmostEqual(r["estimate_us"], 1.25)
        r = a.crossing(t, [0, .5, 2.5, 3, 4], "flux_loss", 5, "linear")
        self.assertTrue(r["right_censored"])
        self.assertEqual(r["last_below_us"], 4)
        for k in ("estimate_us", "linear_us", "first_observed_us"):
            self.assertIsNone(r[k])
        self.assertIsNone(a.crossing([0, 1], [0, 11], "B4_0", 10, "log")["estimate_us"])

    def test_windows_do_not_restart(self):
        hist = [dict(ns=i*250, retain=100, B4_0=0, B4_25=0, B4_50=0, both10=58)
                for i in range(6)]
        self.assertTrue(a.lifetime(hist)["standard_right_censored"])
        hist[2]["both10"] = 57
        hist[4]["B4_50"] = 10.
        self.assertEqual(len(a.crossings(hist)), 9)
        r = a.lifetime(hist)
        self.assertEqual((r["standard_us"], r["topology_sensitive_us"]), (.75, .25))
        self.assertEqual(a.lifetime(hist, .6)["standard_us"], .5)
        self.assertIsNone(a.lifetime(hist, 0.)["trustworthy_us"])
        hist[1]["retain"] = 99.
        self.assertEqual(a.lifetime(hist)["standard_us"], 0.)

    def test_replay_per_metric(self):
        ref = dict(ns=4000, retain=99.86013, B4_25=3.17179, B4_50=2.52766,
                   N4_25=1.72601, both10=51, both15=61, both20=62)
        self.assertTrue(a.replay_check(ref)["passed"])
        for k in ("B4_25", "B4_50", "N4_25", "retain", "both10", "both15", "both20"):
            tol = 3 if k.startswith("both") else .05 if k == "retain" else ref[k]*.05
            for mult, passed in ((.99, True), (1.01, False)):
                self.assertEqual(a.replay_check({**ref, k: ref[k]-mult*tol})["passed"], passed)
        with self.assertRaises(ValueError):
            a.replay_check(dict(ref, ns=3999))

    def test_directional_censoring(self):
        tr = [dict(flux_level=.2, azimuth_deg=angle, direction=d, distance_mm=x, length_m=l,
                   status="axial" if x is None else "crossed_inner_plane_again")
              for angle, pair in enumerate([[(8., 2.), (6., 1.)], [(None, .5), (1., 1.)]])
              for d, (x, l) in zip((-1, 1), pair)]
        row = a.return_summary(tr)
        self.assertEqual((row["complete"], row["both10"], row["axial_censored_dirs"]), (1, 1, 1))
        self.assertEqual((row["median"], row["med_mm_m"]), (8, 6))

    def test_rates_and_high_include_n4_and_nyquist(self):
        phi = np.arange(128)*np.pi/64
        base = np.ones((1, 2, 128))
        w = np.ones(2)
        rows = []
        for i in range(8):
            amp = .01*np.exp(i*.25*.7) if i else 0.
            v = base*(1+amp*(np.cos(4*phi)+(-1.)**np.arange(128)))
            rows.extend(a.mode_rows(i*500, 25, "N", v, base, w))
        self.assertAlmostEqual(rows[-3]["high"], 100*amp*np.sqrt(1.5))
        r = [x for x in a.rates(rows) if x["component"] == "n4" and x["parity"] == "total"]
        self.assertEqual(len(r), 6)
        self.assertAlmostEqual(r[0]["gamma_per_us"], .7)
        self.assertIsNone(r[0]["fit5_per_us"])
        self.assertAlmostEqual(r[-1]["fit5_per_us"], .7)


    def test_health_audits_rho_and_distinguishes_warnings(self):
        import json
        from dataclasses import replace
        from pathlib import Path
        from types import SimpleNamespace
        from unittest.mock import patch

        spec = replace(a.schedule(26), nsteps=10, snapshot_stride=5, monitor_stride=2)
        table = {}
        for key, count in dict(rho_bounds=4, count=6, energy=3, extrema=10).items():
            x = table[key] = np.ones((11, count))
            x[:, 0] = np.arange(11)
            x[:, 1] = x[:, 0]*5e-10
        table["count"][:, 2:4] = 87_490_560
        table["extrema"][5, 5] = 4e5
        stats = dict(loader="pec14", grid=list(a.GRID.shape), dx=.01, weight=1,
                     count=87_490_560, phi_mWb=100)
        log = "".join(f"STEP {i} ends.\nB-field update 1st half: 5 accepted, 0 rejected\n"
                      "B-field update 2nd half: 5 accepted, 0 rejected\n" for i in range(1, 11))
        text = {"stats.json": json.dumps(stats), "steps.txt": log+"AMReX (26.11) finalized", "exit": "0"}
        wall = [dict(step=i, ns=i/2, wall_E=1., inner_E=2., fluid_nmin=1e20, fluid_under=0)
                for i in spec.monitor_steps]
        native = dict(Et=0., deltaBn=0., force_rel=.02)

        def health():
            return a._health(spec, Path("work"), Path("out"), SimpleNamespace(rw=.522),
                             a.GRID, native, native, wall, False)

        with (patch.object(Path, "read_text", lambda p: text[p.name]),
              patch.object(Path, "glob", return_value=[Path(f"step{i}") for i in spec.snapshot_steps]),
              patch.object(Path, "is_file", return_value=True),
              patch.object(a.np, "loadtxt", side_effect=lambda p, **kw: table[p.stem]),
              patch.object(a.np, "load"), patch.object(a, "verify_warpx", return_value=0.),
              patch.object(a, "_snapshot", return_value=(None, np.ones(4))),
              patch.object(a.old, "_midplane_flux", return_value={"flux_mWb": 100})):
            result = health()
            self.assertTrue(result["passed"])
            self.assertEqual(result["first_alert_us"]["E_warning"], .0025)
            self.assertIsNone(result["first_failure_us"])
            table["extrema"][9, 5] = 5e5
            self.assertEqual(health()["first_failure_us"], .0045)
            table["rho_bounds"] = table["rho_bounds"][:-1]
            self.assertFalse(health()["checks"]["rho_bounds"])
            self.assertEqual(health()["first_failure_us"], .0045)
            table["extrema"][9, 5] = 0.
            self.assertEqual(health()["first_failure_us"], .005)
            text["steps.txt"] = text["steps.txt"].replace("0 rejected", "1 rejected", 1)
            self.assertEqual(health()["rejected"], 1)
            self.assertFalse(health()["checks"]["substeps"])

    def test_dense_contract_in_memory(self):
        import csv
        import io
        from pathlib import Path
        from unittest.mock import patch

        spec = a.schedule(26)
        out = {}
        verdict = dict(passed=True, first_failure_us=7.8, first_alert_us={})
        def frame(step):
            meta = dict(step=step, ns=step/2)
            f = step/8000
            row = dict(**meta, flux=100-.13987*f, B4_0=4*f, B4_25=3.17179*f,
                       B4_50=2.52766*f, N4_25=1.72601*f, both10=51, both15=61, both20=62)
            modes = [dict(**meta, field=label, sigma=mm, parity=p, noise_rms=0.,
                          high=f, abs_high=.1, **{f"n{n}": f for n in range(1, 7)},
                          **{f"abs{n}": f+.1 for n in range(1, 7)})
                     for mm in (0, 25, 50) for p in ("total", "even", "odd") for label in "BN"]
            slices = {f"{key}_{step}": np.ones((4, 4), np.float32)
                      for key in ("mid_n", "mid_Bz", "mer_n", "mer_Bz")}
            if step == 0:
                slices.update({k: np.ones(4, np.float32) for k in "xyz"})
            return (modes, row, dict(**meta, flux_mWb=row["flux"]), [meta]*128,
                    [meta]*(4 if step == 16000 else 2), slices)

        def store(path, data, **kwargs):
            out[path.name] = data

        real_load = np.load
        with (patch.object(a, "_init_worker"), patch.object(a, "_frame", side_effect=frame),
              patch.object(a, "_surfaces"), patch.object(a, "publish", side_effect=store),
              patch.object(a.np, "load", side_effect=lambda p, **kw: real_load(io.BytesIO(out[p.name]), **kw))):
            a._dense(spec, None, Path("out"), type("Eq", (), {"rw": .522, "E": 1.5}),
                     None, None, 1, verdict, None)
        for key, count in dict(modes=594, rates=3906, lines=4224, refine=68, hist=33, disk=33,
                               crossings=9).items():
            rows = list(csv.DictReader(io.StringIO(out[key+".csv"].decode())))
            self.assertEqual(len(rows), count)
        self.assertTrue(verdict["replay"]["passed"])
        self.assertTrue(verdict["slices_verified"])
        self.assertEqual(verdict["lifetime"]["trustworthy_us"], 7.75)

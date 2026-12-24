"""In-situ reduction of Exp 25/26 snapshots, after the MPI solver exits."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import io
import json
import multiprocessing
import os
from pathlib import Path
import re
import tempfile

if __name__ in ("__main__", "__mp_main__"):
    for _lib in ("OMP", "OPENBLAS", "MKL"):
        os.environ[_lib + "_NUM_THREADS"] = "1"

import numpy as np
from scipy.optimize import brentq

from . import analysis as old
from . import harmonics as h
from . import storage
from .baselines import get_metadata
from .campaign_types import EXP25, EXP26, RunSpec, SeedSpec
from .equilibrium import load_npz
from .legacy import ROOT, bind
from .loading import Grid, verify_warpx
from .pressure import RS, QE

SW = get_metadata("V7-SW")
GRID = Grid(tuple(SW["warpx_3d_4us"]["grid"]), SW["warpx_3d_4us"]["dx_m"])
PAIRS = {"C": ("C1", "C2", 4, .002), "S": ("C3", "C4", 4, .002),
         "half": ("C5", "C6", 4, .001),
         **{f"M{n}": (f"M{n}p", f"M{n}m", n, .002) for n in (3, 1, 2)}}
TARGET = {4: "even", 3: "even", 1: "odd", 2: "even"}
CASES = ("C0", *(case for p, m, *_ in PAIRS.values() for case in (p, m)))


def _case_name(s):
    return s.translate(str.maketrans("+−-", "pmm"))


def _seed(case):
    if case == "C0":
        return SeedSpec(case, 0, "even", "zero", 0., 0)
    for name, (p, m, n, eps) in PAIRS.items():
        if case in (p, m):
            kind = "mode_informed" if n in (1, 2) else "analytical"
            return SeedSpec(case, n, TARGET[n], kind, eps, 1 if case == p else -1,
                            22.5 if name == "S" else 0.)
    raise ValueError(case)


def schedule(experiment, case="V7-SW"):
    if experiment == 25:
        if case not in CASES:
            raise ValueError("unknown Exp 25 case")
        return RunSpec(case, 25, "V7-SW", "pec7_drift", 4800, 400, 100, "00:50:00", _seed(case))
    if experiment == 26:
        return RunSpec(case, 26, "V7-SW", "pec14", 16000, 500, 100, "02:15:00")
    raise ValueError(experiment)


def check_root(path, experiment):
    base = Path(path).resolve()
    allowed = (EXP25 if experiment == 25 else EXP26).resolve()
    if base.is_relative_to(ROOT) and not base.is_relative_to(allowed):
        raise PermissionError(f"outside Exp {experiment}: {base}")
    return base


def publish(path, data, *, root=None):
    """Bound permanent outputs including the old file during atomic replacement."""
    path = Path(path)
    if root is not None:
        if not path.resolve().is_relative_to(root):
            raise PermissionError(path)
        storage.budget(storage.footprint(root), len(data))
    path.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write(data)
        except BaseException:
            f.close()
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def save_csv(path, rows, root=None):
    bind(storage.save_csv, publish=lambda p, b: publish(p, b, root=root))(path, rows)


def save_json(path, data, root=None):
    bind(storage.save_json, publish=lambda p, b: publish(p, b, root=root))(path, data)


def crossing(t, y, signal, threshold, method):
    """Exp 20 counts all above-threshold frames, even after a recrossing."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    if (not len(t) or t.shape != y.shape or not np.isfinite([t, y]).all()
            or not np.all(np.diff(t) > 0) or method not in ("log", "linear")):
        raise ValueError("invalid crossing series")
    hits = np.flatnonzero(y >= threshold)
    j = int(hits[0]) if len(hits) else len(t)
    row = dict(signal=signal, threshold_pct=threshold, method=method, hits=len(hits),
               last_below_us=t[j-1] if j else None, first_observed_us=t[j] if len(hits) else None,
               left_pct=y[j-1] if j else None, right_pct=y[j] if len(hits) else None,
               estimate_us=None, linear_us=None, right_censored=not len(hits))
    if 0 < j < len(t):
        a, b = y[j-1:j+1]
        dt = t[j] - t[j-1]
        linear = t[j-1] + dt*(threshold-a)/(b-a)
        row["linear_us"] = linear
        if method == "linear" or threshold == b:
            row["estimate_us"] = linear
        elif a > 0:
            row["estimate_us"] = t[j-1] + dt*np.log(threshold/a)/np.log(b/a)
    return row


def crossings(hist):
    t = [r["ns"]/1000 for r in hist]
    rows = [crossing(t, [100-r["retain"] for r in hist], "flux_loss", v, "linear")
            for v in (1, 5, 10)]
    for mm in h.SIGMAS:
        key = f"B4_{mm}"
        rows.extend(crossing(t, [r[key] for r in hist], key, v, "log") for v in (10, 20))
    return rows


def lifetime(hist, first_failure_us=None):
    """Uninterrupted initial intervals. None means even the initial point failed."""
    t = np.array([r["ns"]/1000 for r in hist])
    healthy = (t < first_failure_us) if first_failure_us is not None else np.ones(len(t), bool)
    standard = healthy & [r["retain"] > 99 and all(r[f"B4_{mm}"] < 10 for mm in h.SIGMAS)
                           for r in hist]
    topology = standard & [r["both10"] >= 58 for r in hist]

    def last(mask):
        stop = np.flatnonzero(~mask)
        end = stop[0] if stop.size else len(t)
        return float(t[end-1]) if end else None

    return dict(standard_us=last(standard), topology_sensitive_us=last(topology),
                trustworthy_us=last(healthy), standard_right_censored=bool(standard.all()),
                topology_right_censored=bool(topology.all()))


def replay_check(row):
    ref = SW["warpx_3d_4us"]
    mapping = dict(retain="retain_pct", B4_25="B_n4_25_pct", B4_50="B_n4_50_pct",
                   N4_25="N_n4_25_pct", both10="both10", both15="both15", both20="both20")
    if row["ns"] != 4000:
        raise ValueError("replay requires the exact 4 us snapshot")
    metrics = {}
    for k, key in mapping.items():
        expected = ref[key]
        tol = 3 if k.startswith("both") else .05 if k == "retain" else .05*expected
        metrics[k] = dict(value=row[k], reference=expected, tolerance=tol,
                          passed=bool(abs(row[k]-expected) <= tol + 1e-12))
    return dict(passed=all(v["passed"] for v in metrics.values()), metrics=metrics)


def rates(modes):
    """Trailing fits use five positive samples. Flag amplitudes below the
    larger of initial asymmetry and the unresolved high-order RMS (n=7..64).
    This diagnostic flag does not censor lifetime or alter a fitted value.
    """
    groups = {}
    for r in modes:
        groups.setdefault((r["field"], r["sigma"], r["parity"]), []).append(r)
    rows = []
    for (field, mm, parity), pts in groups.items():
        t = np.array([p["ns"]/1000 for p in pts])
        for key in ("n1", "n2", "n3", "n4", "n5", "n6", "high"):
            y = np.array([p[key] for p in pts])
            initial = pts[0]["abs" + (key[1:] if key != "high" else "_high")]
            floor = np.maximum(initial, [p["noise_rms"] for p in pts])
            for j in range(2, len(t)):
                if min(y[j-1:j+1]) <= 0:
                    continue
                slope = np.log(y[j]/y[j-1])/(t[j]-t[j-1])
                win = slice(j-4, j+1)
                fit = None
                if j >= 5 and np.all(y[win] > 0):
                    fit = h.log_fit(t[win], y[win], t[j-4], t[j])
                rows.append(dict(field=field, sigma=mm, parity=parity, component=key,
                                 start_us=t[j-1], end_us=t[j], gamma_per_us=slope,
                                 gamma_tau=slope * SW["equilibrium_2d"]["tau_us"],
                                 noise=bool(np.any(y[j-1:j+1] <= floor[j-1:j+1])),
                                 fit5_per_us=fit and fit["slope"], fit5_r2=fit and fit["r2"],
                                 fit5_noise=fit and bool(np.any(y[win] <= floor[win]))))
    return rows


def mode_rows(step, mm, field, samples, initial, weights):
    delta = h.spectrum(samples - initial, field, weights)
    absolute = h.spectrum(samples, field, weights)
    norm = np.dot(weights, np.mean(np.sum(initial**2, axis=0), axis=-1))
    if not norm > 0:
        raise ValueError("empty normalization field")
    rows = []
    for channel in delta:
        a, b = (100*np.sqrt(p[channel]/norm) for p in (delta, absolute))
        rows.append(dict(step=step, ns=step/2, sigma=mm, field=field, parity=channel,
                         **{f"n{i}": a[i] for i in range(1, 7)}, high=np.linalg.norm(a[3:]),
                         **{f"abs{i}": b[i] for i in range(1, 7)}, abs_high=np.linalg.norm(b[3:]),
                         noise_rms=np.sqrt(np.mean(a[7:]**2))))
    return rows


def return_summary(traces):
    """Each adjacent pair is one seed in the two directions of old._trace_lines."""
    for r in traces:
        r["censored"] = r["status"] == "axial"
        r["mm_per_m"] = None if r["distance_mm"] is None else r["distance_mm"]/r["length_m"]
    for a, b in zip(traces[::2], traces[1::2], strict=True):
        if (a["flux_level"], a["azimuth_deg"], a["direction"]) != (
                b["flux_level"], b["azimuth_deg"], -b["direction"]):
            raise ValueError("unpaired field lines")

    def worst(key):
        return np.array([np.inf if r[key] is None else r[key] for r in traces]).reshape(-1, 2).max(1)

    d = worst("distance_mm")
    ok = np.isfinite(d)
    med, p90 = np.percentile(d[ok], [50, 90]) if ok.any() else (None, None)
    rate, tail = np.percentile(worst("mm_per_m")[ok], [50, 90]) if ok.any() else (None, None)
    return dict(complete=int(ok.sum()), both10=int((d <= 10).sum()),
                both15=int((d <= 15).sum()), both20=int((d <= 20).sum()),
                median=med, p90=p90, med_mm_m=rate, p90_mm_m=tail,
                axial_censored_dirs=sum(r["censored"] for r in traces))


def _snapshot(work, grid, step):
    from v1.plotfile import read_plot
    k, t, ax, f = read_plot(work / f"fields/step{step:06d}", ["Bx", "By", "Bz", "rho"])
    if k != step or not np.isclose(t, step*5e-10, rtol=1e-8, atol=1e-15):
        raise ValueError(f"wrong snapshot step or time at {step}")
    for x, n in zip(ax, grid.shape):
        if not np.allclose(x, (np.arange(n) - (n-1)/2)*grid.dx, atol=1e-12, rtol=0):
            raise ValueError("wrong Cartesian cell centres")
    return ax, np.stack([f["Bx"], f["By"], f["Bz"], f["rho"]/QE])


def _surfaces(g):
    return {u: RS * brentq(lambda x: x*x*float(g.spl.ev(x, 0.))/g.M - u, 0., g.xo)
            for u in (.2, .4, .6, .8)}


def _init_worker(work, grid, active, radii, rw, elongation, final):
    global _worker
    grids = {"core": h.Quadrature.core(grid.shape, grid.dx)}
    _, first = _snapshot(work, grid, 0)
    reference = {mm: v for _, mm, v in h.observe(first, active, grids)}
    _worker = work, grid, active, radii, rw, elongation, final, grids, reference


def _frame(step):
    work, grid, active, radii, rw, elongation, final, grids, ref = _worker
    ax, data = _snapshot(work, grid, step)
    common = dict(step=step, ns=step/2)
    modes = []
    for _, mm, v in h.observe(data, active, grids):
        for field, sl in (("B", slice(3)), ("N", slice(3, 4))):
            modes.extend(mode_rows(step, mm, field, v[sl], ref[mm][sl], grids["core"].w))
    hist = dict(**common, **old._principal_axes(data[3], ax, elongation))
    hist["flux"] = old._midplane_flux(data[2], ax, rw, grid.dx)["flux_mWb"]
    disk = dict(**common, **old._midplane_flux(data[2], ax, rw, grid.dx, order=3,
                                               nr=round(rw*1000)+1))
    for row in modes:
        if row["parity"] == "total":
            hist[f"{row['field']}4_{row['sigma']}"] = row["n4"]
    refine, lines = [], []
    for ds in ((4., 2., 1., .5) if step == final else (4., 2.)):
        tr = old._trace_lines(ax, data[:3], radii, rw, grid.dx, ds*.001)
        stats = return_summary(tr)
        refine.append(dict(**common, ds=ds, **stats))
        if ds == 2.:
            hist.update(ds=ds, **stats)
            lines.extend(dict(**common, **r) for r in tr)
    iy, iz = (d//2 for d in grid.shape[1:])
    slices = {}
    for key, a in (("Bz", data[2]), ("n", data[3])):
        slices[f"mid_{key}_{step}"] = a[:, :, iz-1:iz+1].mean(2).astype("f4")
        slices[f"mer_{key}_{step}"] = a[:, iy-1:iy+1].mean(1).astype("f4")
    if not step:
        slices.update({k: v.astype("f4") for k, v in zip("xyz", ax)})
    return modes, hist, disk, lines, refine, slices


def _dense(spec, work, out, g, grid, active, workers, health, root):
    init = (work, grid, active, _surfaces(g), g.rw, g.E, spec.nsteps)
    if workers == 1:
        _init_worker(*init)
        frames = list(map(_frame, spec.snapshot_steps))
    else:
        # Spawn after setting these, before worker NumPy initialization.
        for lib in ("OMP", "OPENBLAS", "MKL"):
            os.environ[lib + "_NUM_THREADS"] = "1"
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn"),
                                 initializer=_init_worker, initargs=init) as pool:
            frames = list(pool.map(_frame, spec.snapshot_steps))
    modes, hist, disk, lines, refine, slices = [], [], [], [], [], {}
    for m, r, d, tr, ref, sl in frames:
        modes.extend(m)
        hist.append(r)
        disk.append(d)
        lines.extend(tr)
        refine.extend(ref)
        slices.update(sl)
    for row in hist:
        row["retain"] = 100*row["flux"]/hist[0]["flux"]
    for row in disk:
        row["retain"] = 100*row["flux_mWb"]/disk[0]["flux_mWb"]
    if tuple(map(len, (modes, hist, disk, lines, refine, slices))) != (594, 33, 33, 4224, 68, 135):
        raise ValueError("incomplete dense reduction")
    cross = crossings(hist)
    for name, rows in (("modes", modes), ("rates", rates(modes)), ("hist", hist), ("disk", disk),
                       ("lines", lines), ("refine", refine), ("crossings", cross)):
        save_csv(out / (name + ".csv"), rows, root)
    buf = io.BytesIO()
    np.savez_compressed(buf, **slices)
    publish(out / "slices.npz", buf.getvalue(), root=root)
    with np.load(out / "slices.npz", allow_pickle=False) as pack:
        if set(pack.files) != set(slices):
            raise ValueError("missing slices")
        for key, value in slices.items():
            a = pack[key]
            if a.dtype != np.float32 or not np.isfinite(a).all() or not np.array_equal(a, value):
                raise ValueError(f"bad slice readback {key}")
    checkpoint = next(r for r in hist if r["step"] == 8000)
    replay = replay_check(checkpoint)
    health.update(lifetime=lifetime(hist, health["first_failure_us"]), replay=replay,
                  rate_noise_floor="max(initial absolute amplitude, instantaneous RMS of n=7..64)",
                  slices_verified=True, parity_verified=True, frames=len(hist),
                  axial_status="right-censored at periodic seam")
    health["first_alert_us"].update({f"{r['signal']}_{r['threshold_pct']}pct": r["first_observed_us"]
                                     for r in cross})
    health["first_alert_us"]["both10_below58"] = next(
        (r["ns"]/1000 for r in hist if r["both10"] < 58), None)
    health["passed"] &= replay["passed"]


def _pack(spec, work, out, g, grid, active):
    from .linear import V7Equilibrium

    grids = dict(cylinder=h.Quadrature.cylinder(V7Equilibrium(g), grid.shape, grid.dx),
                 core=h.Quadrature.core(grid.shape, grid.dx))
    pack = dict(case=spec.case, steps=spec.snapshot_steps, sigmas=h.SIGMAS,
                shape=grid.shape, dx=grid.dx, active=active, baseline_sha=SW["sha256"])
    for name, q in grids.items():
        pack[name + "_w"] = q.w
        for mm in h.SIGMAS:
            pack[f"{name}_{mm}"] = np.empty((len(spec.snapshot_steps), 4, len(q.w), 8), complex)
    for i, step in enumerate(spec.snapshot_steps):
        _, data = _snapshot(work, grid, step)
        for name, mm, v in h.observe(data, active, grids):
            a = h.coefficients(v, grids[name].w)[..., 1:9]
            for field, val in (("B", a[:3]), ("N", a[3:])):
                h.parity_power(val, field, grids[name].w)
            pack[f"{name}_{mm}"][i] = a
    # Transient full spatial coefficients. Never round the common background
    # before the polarity subtraction. Compress each channel independently.
    buf = io.BytesIO()
    np.savez_compressed(buf, **pack)
    publish(out / "harmonics.npz", buf.getvalue())
    with np.load(out / "harmonics.npz", allow_pickle=False) as saved:
        for key, a in pack.items():
            if not np.array_equal(saved[key], a):
                raise ValueError(f"bad coefficient readback {key}")
    return buf.tell()


def _runaway(rows):
    wall = [r["wall_E"] for r in rows]
    rise = wall[-1] > 2*wall[0] and sum(b > a for a, b in zip(wall, wall[1:])) >= 4
    return sum(r["wall_E"] > r["inner_E"] for r in rows) >= 4 and (rise or max(wall) > 2e5)


def _health(spec, work, out, g, grid, n0, n10, wall, allow_large):
    nt = spec.nsteps
    init = json.loads((out / "stats.json").read_text())
    log = (out / "steps.txt").read_text()
    rc = int((out / "exit").read_text().strip())
    done = [int(i) for i in re.findall(r"STEP (\d+) ends\.", log)]
    sub = re.findall(r"B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected", log)
    expected = [("1st", "5", "0"), ("2nd", "5", "0")] * nt
    checks = dict(termination=rc == 0 and "AMReX (26.11) finalized" in log,
                  steps=done == list(range(1, nt+1)), substeps=sub == expected,
                  snapshots=sorted(int(p.name[4:]) for p in (work / "fields").glob("step*")
                                   if (p / "Header").is_file()) == list(spec.snapshot_steps),
                  monitor=[r["step"] for r in wall] == list(spec.monitor_steps)
                  and all(abs(r["ns"] - r["step"]/2) < 1e-4 and
                          np.isfinite(list(r.values())).all() for r in wall))
    checks["configuration"] = (init.get("loader") == spec.loader and init.get("grid") == list(grid.shape)
                               and init.get("dx") == grid.dx and init.get("weight", 0) > 0)
    if spec.seed is not None:
        actual = dict(init.get("seed", {}))
        actual["case"] = _case_name(actual.get("case", ""))
        checks["seed"] = all(actual.get(k) == v for k, v in vars(spec.seed).items() if k != "fit_path")
    alerts = {}
    if not all(v for k, v in checks.items() if k not in ("substeps", "termination")):
        alerts["integrity"] = 0.
    reduced = {}
    for key, ncols in (("count", 6), ("energy", 3), ("extrema", 10), ("rho_bounds", 4)):
        try:
            a = np.loadtxt(out / "reducedfiles" / (key + ".txt"), ndmin=2)
        except (ValueError, OSError):
            a = np.empty((0, ncols))
        # A truncated diagnostic must fail integrity without invalidating a
        # complete earlier prefix. Scan that prefix for earlier physical faults.
        size = min(len(a), nt+1) if a.shape[1] >= ncols else 0
        if size:
            b = a[:size]
            good = ((b[:, 0] == np.arange(size)) & np.isfinite(b).all(axis=1)
                    & np.isclose(b[:, 1], b[:, 0]*5e-10, rtol=1e-6, atol=1e-15))
            if not good.all():
                size = int(np.flatnonzero(~good)[0])
        checks[key] = size == len(a) == nt+1
        if not checks[key]:
            alerts[key] = min(nt, size)/2000
        if size:
            reduced[key] = a[:size]
    integrity = all(checks.values())
    if not checks["termination"]:
        alerts["termination"] = nt/2000
    if not checks["substeps"]:
        bad = next((i for i, pair in enumerate(zip(sub, expected)) if pair[0] != pair[1]),
                   min(len(sub), len(expected)))
        alerts["substeps"] = min(nt, bad//2 + 1)/2000
    ax, first = _snapshot(work, grid, 0)
    phi = old._midplane_flux(first[2], ax, g.rw, grid.dx)["flux_mWb"]
    phi_err = abs(phi/init["phi_mWb"] - 1)
    try:
        tsc = verify_warpx(np.load(work / "init/target.npy", mmap_mode="r", allow_pickle=False),
                           first[3], allow_large=allow_large)
    except ValueError:
        tsc = None
    checks["initial"] = bool(n0["force_rel"] < .10 and phi_err < .005 and tsc is not None
                             and tsc < 1e-10 and init["count"] == 87_490_560)
    if not checks["initial"]:
        alerts["initial"] = 0.
    for step, rec in ((0, n0), (10, n10)):
        checks[f"native{step}"] = rec["Et"] == rec["deltaBn"] == 0
        if not checks[f"native{step}"]:
            alerts[f"native{step}"] = step/2000

    def first_event(key, mask, steps=None):
        ids = np.flatnonzero(mask)
        alerts[key] = float((ids[0] if steps is None else steps[ids[0]])/2000) if ids.size else None
        if key != "E_warning":
            checks[key] = not ids.size

    metrics = {}
    if "count" in reduced and init["weight"] > 0:
        c = reduced["count"]
        err = abs(c[:, 4:6]/init["weight"] - 1).max(1)
        first_event("particles", (c[:, 2:4] != 87_490_560).any(1) | (err >= 1e-10))
        metrics.update(weight_error=err.max(), particles_min=c[:, 2:4].min())
    if "energy" in reduced:
        e = reduced["energy"][:, 2]
        if e[0] <= 0:
            checks["heating"] = False
            alerts["heating"] = 0.
        else:
            drift = 100*(e/e[0]-1)
            first_event("heating", e >= 1.03*e[0])
            metrics.update(energy_max_pct=drift.max(), energy_final_pct=drift[-1] if checks["energy"] else None)
    if "extrema" in reduced:
        ext = reduced["extrema"]
        first_event("E_warning", ext[:, 5] >= 4e5)
        first_event("electric", ext[:, 5] >= 5e5)
        metrics.update(E_peak=ext[:, 5].max(), B_peak=ext[:, 9].max())
    if "rho_bounds" in reduced:
        rho = reduced["rho_bounds"]
        first_event("rho_order", rho[:, 3] > rho[:, 2])
        metrics.update(global_nmin=rho[:, 3].min()/QE, global_nmax=rho[:, 2].max()/QE)
    monitor = [r["step"] for r in wall]
    first_event("density", [r["fluid_nmin"] < 1e20 or r["fluid_under"] > 0 for r in wall], monitor)
    first_event("wall_runaway", [_runaway(wall[i-5:i+1]) for i in range(5, len(wall))], monitor[5:])
    if wall:
        metrics.update(fluid_min=min(r["fluid_nmin"] for r in wall),
                       wall_peak=max(r["wall_E"] for r in wall))
    failure = min((t for k, t in alerts.items() if k != "E_warning" and t is not None), default=None)
    return dict(case=spec.case, baseline_sha=SW["sha256"], steps=len(done),
                accepted=sum(int(v) for _, v, _ in sub), rejected=sum(int(v) for _, _, v in sub),
                checks=checks, integrity=integrity, numerical_health=all(checks.values()),
                passed=all(checks.values()), first_failure_us=failure, first_alert_us=alerts,
                phi_error=phi_err, tsc_to_warpx=tsc, native0=n0, native10=n10, **metrics)


def _manifest(out, table, spec, root):
    # Retain binary receipts deposited by the immutable Slurm launcher.
    manifest = out / "manifest.sha256"
    hashes = {}
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            if line.strip():
                digest, name = line.split(maxsplit=1)
                hashes[name] = digest
    hashes[str(table.resolve())] = storage.digest(table)
    binary = (ROOT / "v7/build/pec7_drift" if spec.experiment == 25 else
              ROOT / "experiments/14_v6_pec_e15_smoke/build/pec14")
    if binary.is_file():
        key = str(binary.resolve())
        digest = storage.digest(binary)
        if hashes.get(key, digest) != digest:
            raise ValueError("binary changed during job")
        hashes[key] = digest
    for p in sorted(out.rglob("*")):
        if p.is_file() and p != manifest:
            hashes[p.relative_to(out).as_posix()] = storage.digest(p)
    publish(manifest, "".join(f"{v}  {k}\n" for k, v in hashes.items()).encode(), root=root)


def run(spec, table, work, out, *, workers=1, allow_large=False):
    GRID.check(allow_large)
    if work.resolve().parent != Path("/dev/shm") or workers < 1:
        raise ValueError("expected a job-private /dev/shm directory and positive worker count")
    out = check_root(out, spec.experiment)
    out.mkdir(parents=True, exist_ok=True)
    root = (EXP26.resolve() if out.is_relative_to(EXP26) else out) if spec.experiment == 26 else None
    if storage.digest(table) != SW["sha256"]:
        raise ValueError("Exp 25/26 require the registered V7-SW equilibrium")
    g = load_npz(table)
    # The stage runner normally stages receipts before invoking Python.
    diagnostics = ("extrema", "count", "energy", "rho_bounds")
    receipts = ["inputs", "stats.json", "exit", "steps.txt"]
    for name in receipts + [f"reducedfiles/{k}.txt" for k in diagnostics]:
        src = (work / "diags" if name.startswith("reducedfiles") else work) / name
        if not (out / name).exists() and src.is_file():
            publish(out / name, src.read_bytes(), root=root)
    if not (out / "steps.txt").exists():
        with (work / "warpx.log").open(errors="replace") as f:
            log = "".join(line for line in f if re.search(r"STEP \d+ ends\.|B-field update|finalized", line))
        publish(out / "steps.txt", log.encode(), root=root)
    active, n0, n10 = old._native_audit(work, out, g, GRID, allow_large=allow_large)
    wall, _ = old._wall_audit(work, out, "long", GRID, g.rw, active)
    health = _health(spec, work, out, g, GRID, n0, n10, wall, allow_large)
    if spec.experiment == 25:
        health["harmonics_bytes"] = _pack(spec, work, out, g, GRID, active)
        health.update(frames=len(spec.snapshot_steps), parity_verified=True)
        save_json(out / "stability.json", health)
    else:
        _dense(spec, work, out, g, GRID, active, workers, health, root)
        save_json(out / "verdict.json", health, root)
    _manifest(out, table, spec, root)
    return health


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("exp25", "exp26"))
    for name in ("table", "work", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--case", choices=CASES, type=_case_name)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--allow-large", action="store_true")
    args = parser.parse_args()
    if (args.mode == "exp25") != bool(args.case):
        parser.error("--case is required only for exp25")
    spec = schedule(25, args.case) if args.case else schedule(26)
    result = run(spec, args.table, args.work, args.out,
                 workers=args.workers, allow_large=args.allow_large)
    print(json.dumps(result, default=lambda a: a.item(), indent=2, allow_nan=False))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

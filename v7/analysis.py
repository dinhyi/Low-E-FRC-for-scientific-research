"""In-situ /dev/shm 3D WarpX gate & long-run diagnostics for V7 PEC benchmarks.

Runs on the HPC compute node inside the job's /dev/shm work directory so raw 3D
plotfiles never consume /public quota. Writes only lightweight CSV/JSON receipts
and compact 2D slices (< 5 MB per run) to the output directory.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import brentq

from .equilibrium import load_npz
from .legacy import ROOT
from .loading import Grid, _force_error, verify_warpx
from .pressure import NB, QE, RS


def _write_csv(path: Path, rows: list[dict]):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def _read_native(work: Path, step: int, shape: tuple[int, int, int]):
    fields = np.empty((6, *shape))
    flags = np.empty_like(fields, dtype=np.int32)
    covered = np.zeros(shape, dtype=bool)
    for path in work.glob(f"native_{step}_*.bin"):
        with path.open("rb") as f:
            head = np.fromfile(f, "<i4", 6).astype(int)
            i, j, k = head[3:]
            sl = tuple(slice(a, a + b) for a, b in zip(head[:3], head[3:]))
            if covered[sl].any():
                raise ValueError("overlapping native patches")
            covered[sl] = True
            for arr in (fields, flags):
                arr[(slice(None),) + sl] = (
                    np.fromfile(f, arr.dtype, 6 * i * j * k)
                    .reshape(6, k, j, i)
                    .transpose(0, 3, 2, 1)
                )
    if not covered.all() or not np.isfinite(fields).all():
        raise ValueError(f"missing or nonfinite native snapshot step={step}")
    return fields[:3], fields[3:], flags


def _native_audit(work: Path, out: Path, g, grid: Grid, *, allow_large: bool):
    B0, E0, flags0 = _read_native(work, 0, grid.shape)
    active = flags0[2, :, :, 0].astype(bool)
    if not np.array_equal(flags0[2] > 0, np.broadcast_to(active[:, :, None], grid.shape)):
        raise ValueError("axially varying EB mask")
    np.savetxt(out / "active.csv", active.astype(int), fmt="%d", delimiter=",")

    def edge_metrics(B, E, flags):
        et, db, norm = [], [], []
        for ax in (0, 1):
            face = active ^ np.roll(active, 1, ax)
            for j, mask in [(1 - ax, face), (2, face | np.roll(face, 1, 1 - ax))]:
                if not mask.any() or flags[3 + j][mask].any():
                    raise ValueError("unexpected EB electric update mask")
                et.append(float(abs(E[j][mask]).max()))
            db.append(float(abs(B[ax][face] - B0[ax][face]).max()))
            norm.append(float(abs(B[ax][face]).max()))
        return dict(Et=max(et), deltaBn=max(db), normal=max(norm))

    ref = np.load(work / "init/target.npy", mmap_mode="r", allow_pickle=False)
    n0 = edge_metrics(B0, E0, flags0)
    n0["force_rel"] = _force_error(B0, ref, g.rw, grid)
    (out / "native0.json").write_text(json.dumps(n0, indent=2))

    B10, E10, flags10 = _read_native(work, 10, grid.shape)
    n10 = edge_metrics(B10, E10, flags10)
    (out / "native10.json").write_text(json.dumps(n10, indent=2))
    return active, n0, n10


def _wall_audit(work: Path, out: Path, mode: str, grid: Grid, rw: float, active_2d: np.ndarray):
    sys.path.insert(0, str(ROOT / "v1"))
    from plotfile import read_plot

    shape = grid.shape
    reg = np.broadcast_to(active_2d[:, :, None], shape)
    x = (np.arange(shape[0]) - (shape[0] - 1) / 2) * grid.dx
    y = (np.arange(shape[1]) - (shape[1] - 1) / 2) * grid.dx
    r = np.broadcast_to(np.hypot(x[:, None], y[None, :])[:, :, None], shape)
    geom = r < rw
    near = reg & (r > rw - 0.020)
    inner = reg & (r <= rw - 0.020)
    cut = geom & ~reg

    folder = work / ("fields" if mode == "gate" else "monitor")
    rows = []
    for p in sorted(folder.glob("step*")):
        step, t, axes, data = read_plot(p, ["rho", "Ex", "Ey", "Ez"])
        n = data["rho"] / QE
        E = np.sqrt(data["Ex"] ** 2 + data["Ey"] ** 2 + data["Ez"] ** 2)
        idx = np.unravel_index((E * reg).argmax(), shape)
        row = dict(step=int(step), ns=float(t * 1e9), r_peak=float(r[idx]), z_peak=float(axes[2][idx[2]]))
        for key, mask in [("fluid", reg), ("wall", near), ("cut", cut), ("inner", inner)]:
            nv, ev = n[mask], E[mask]
            row.update({
                f"{key}_nmin": float(nv.min()),
                f"{key}_under": int((nv < 1.e20).sum()),
                f"{key}_E": float(ev.max()),
                f"{key}_Erms": float(np.sqrt(np.mean(ev**2))),
                f"{key}_nmean": float(nv.mean()),
            })
        rows.append(row)
    _write_csv(out / "wall.csv", rows)

    dens_rows = []
    if mode == "gate":
        for p in sorted((work / "density").glob("step*")):
            step, _, _, data = read_plot(p, ["rho"])
            n = data["rho"] / QE
            dens_rows.append(dict(
                step=int(step),
                minimum=float(n[reg].min()),
                under=int((n[reg] < 1.e20).sum()),
                cut_min=float(n[cut].min()),
                cut_under=int((n[cut] < 1.e20).sum()),
                wall_min=float(n[near].min()),
            ))
        _write_csv(out / "density.csv", dens_rows)
    return rows, dens_rows


def _verdict(work: Path, out: Path, mode: str, g, grid: Grid, n0: dict, n10: dict,
             wall_rows: list[dict], dens_rows: list[dict], *, allow_large: bool):
    sys.path.insert(0, str(ROOT / "v1"))
    from plotfile import read_plot

    nt = 800 if mode == "gate" else 8000
    stride = 20 if mode == "gate" else 100
    log = (out / "steps.txt").read_text(encoding="utf-8")
    init = json.loads((out / "stats.json").read_text(encoding="utf-8"))
    rc = int((out / "exit").read_text(encoding="utf-8").strip())

    def load_red(name):
        a = np.loadtxt(out / "reducedfiles" / f"{name}.txt", ndmin=2)
        if not (np.array_equal(a[:, 0], np.arange(nt + 1)) and np.isfinite(a).all()):
            raise ValueError(f"incomplete reducedfile {name}")
        return a

    en = load_red("energy")
    cnt = load_red("count")
    ext = load_red("extrema")

    steps_done = [int(i) for i in re.findall(r"STEP (\d+) ends\.", log)]
    sub = re.findall(r"B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected", log)
    oksteps = (rc == 0 and "AMReX (26.11) finalized" in log
               and steps_done == list(range(1, nt + 1))
               and sub == [("1st", "5", "0"), ("2nd", "5", "0")] * nt)

    drift = 100.0 * (en[:, 2] / en[0, 2] - 1.0)
    weight_err = float(np.max(np.abs(cnt[:, 4] / init["weight"] - 1.0)))

    # Third-layer WarpX deposition check on step000000
    step0, _, xyz0, d0 = read_plot(work / "fields/step000000", ["rho", "Bz"])
    if step0 != 0:
        raise ValueError("missing step000000")
    ref = np.load(work / "init/target.npy", mmap_mode="r", allow_pickle=False)
    tsc_to_warpx = verify_warpx(ref, d0["rho"] / QE, allow_large=allow_large)
    rr = np.linspace(0.0, g.rw, 241)
    th = np.arange(128) * np.pi / 64
    x, y = rr[:, None] * np.cos(th), rr[:, None] * np.sin(th)
    coords = [(v - ax[0]) / grid.dx for v, ax in zip((x, y, np.zeros_like(x)), xyz0)]
    bz0 = map_coordinates(d0["Bz"], coords, order=1)
    phi0 = float(-2e3 * np.pi * cumulative_trapezoid(bz0.mean(1) * rr, rr, initial=0.0).min())
    phi_err = float(abs(phi0 / init["phi_mWb"] - 1.0))

    wall_steps = [r["step"] for r in wall_rows]
    if wall_steps != list(range(0, nt + 1, stride)):
        raise ValueError("incomplete wall monitor steps")
    late = wall_rows[-6:]
    wall_e = [r["wall_E"] for r in late]
    inner_e = [r["inner_E"] for r in late]
    wall_rise = wall_e[-1] > 2 * wall_e[0] and sum(b > a for a, b in zip(wall_e, wall_e[1:])) >= 4
    wall_runaway = sum(a > b for a, b in zip(wall_e, inner_e)) >= 4 and (wall_rise or max(wall_e) > 2.e5)

    checks = dict(
        steps=bool(oksteps),
        particles=bool((cnt[:, 2] == init["count"]).all() and weight_err < 1e-10),
        zero=bool(n0["Et"] == 0 and n0["force_rel"] < 0.10 and tsc_to_warpx < 1e-10 and phi_err < 0.005),
        native=bool(n10["Et"] == 0 and n10["deltaBn"] == 0),
        electric=bool(float(ext[:, 5].max()) < 5e5 and not wall_runaway),
        density=bool(max(r["fluid_under"] for r in wall_rows) == 0),
        heating=bool(float(drift.max()) < 3.0),
    )
    if mode == "gate":
        checks["density"] = bool(
            checks["density"]
            and len(dens_rows) == 801
            and max(r["under"] for r in dens_rows) == 0
            and min(r["minimum"] for r in dens_rows) >= 1e20
        )
        checks["cut"] = bool(
            min(r["cut_min"] for r in dens_rows) > 0
            and wall_rows[-1]["cut_nmean"] > 0.90 * wall_rows[0]["cut_nmean"]
        )

    result = dict(
        mode=mode,
        steps=len(steps_done),
        substeps=sum(int(i) for _, i, _ in sub),
        rejected=sum(int(j) for _, _, j in sub),
        phi0_mWb=phi0,
        phi_error=phi_err,
        force_rel_0=n0["force_rel"],
        tsc_to_warpx=tsc_to_warpx,
        E_peak=float(ext[:, 5].max()),
        E_peak_ns=float(ext[int(ext[:, 5].argmax()), 1] * 1e9),
        B_peak=float(ext[:, 9].max()),
        wall_peak=float(max(r["wall_E"] for r in wall_rows)),
        fluid_min=float(min(r["fluid_nmin"] for r in wall_rows)),
        cut_min=float(min(r["cut_nmin"] for r in wall_rows)),
        max_below=int(max(r["fluid_under"] for r in wall_rows)),
        weight_error=weight_err,
        energy_final_pct=float(drift[-1]),
        energy_max_pct=float(drift.max()),
        checks=checks,
        passed=all(checks.values()),
    )
    (out / "verdict.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2), flush=True)
    return result


def _midplane_flux(bz, axis, rw, dx, order=1, nr=241):
    rr = np.linspace(0.0, rw, nr)
    th = np.arange(128 if order == 1 else 256) * (2 * np.pi / (128 if order == 1 else 256))
    x, y = rr[:, None] * np.cos(th), rr[:, None] * np.sin(th)
    coords = [(v - a[0]) / dx for v, a in zip((x, y, np.zeros_like(x)), axis)]
    val = map_coordinates(bz, coords, order=order)
    loc = -2e3 * np.pi * cumulative_trapezoid(val * rr[:, None], rr, axis=0, initial=0.0)
    flux = loc.mean(axis=1)
    j = int(np.argmax(flux))
    return dict(
        flux_mWb=float(flux[j]),
        O_radius_m=float(rr[j]),
        azimuthal_spread_pct=float(100.0 * loc[j].std() / max(flux[j], 1e-12)),
        Bz_center_T=float(val[0, 0]),
        Bz_std_O_T=float(val[j].std()),
    )


def _principal_axes(n, ax, E):
    x, y, z = np.ix_(*ax)
    sel = x * x + y * y + (z / E) ** 2 < 0.44**2
    pos = np.stack([u[sel] for u in np.broadcast_arrays(x, y, z)])
    w = np.maximum(n[sel] - NB, 0.0)
    pos -= (pos @ w / w.sum())[:, None]
    cov = (pos * w) @ pos.T / w.sum()
    vals, vec = np.linalg.eigh(cov)
    rank = 2 if E > 1.0 else 0
    return dict(
        major_tilt_deg=float(np.degrees(np.arccos(np.clip(abs(vec[2, rank]), 0.0, 1.0)))),
        major_gap=float(abs(vals[rank] - vals[1])),
        odd_n1=float(2 * np.hypot(cov[0, 2], cov[1, 2]) / np.trace(cov)),
    )


def _trace_lines(axis, field, radii, rw, dx, ds, limit=4.0):
    flux_fraction, angle, sign = (
        q.reshape(-1)
        for q in np.meshgrid([0.2, 0.4, 0.6, 0.8], np.arange(16) * np.pi / 8, [-1, 1], indexing="ij")
    )
    radius = np.array([radii[float(u)] for u in flux_fraction])
    start = np.column_stack([radius * np.cos(angle), radius * np.sin(angle), np.zeros_like(angle)])
    p = start.copy()
    half = np.zeros(len(p), bool)
    state = np.full(len(p), "length_limit", dtype="U30")
    stop = np.zeros(len(p), bool)
    dist = np.full(len(p), np.nan)
    arc = np.zeros(len(p))
    origins = np.array([v[0] for v in axis])[:, None]
    z_lim = abs(axis[2][-1]) - 0.5 * dx
    r_o_sep = RS / np.sqrt(2.0)

    def direction(pts, sgn):
        uv = (pts.T - origins) / dx
        b = np.stack([map_coordinates(v, uv, order=1, mode="nearest") for v in field], axis=1)
        strength = np.linalg.norm(b, axis=1)
        return b * (sgn / np.maximum(strength, 1e-16))[:, None], strength < 1e-9

    for _ in range(int(np.ceil(limit / ds))):
        ids = np.flatnonzero(~stop)
        if not len(ids):
            break
        prev = p[ids]
        s = sign[ids]
        k1, m1 = direction(prev, s)
        k2, m2 = direction(prev + 0.5 * ds * k1, s)
        k3, m3 = direction(prev + 0.5 * ds * k2, s)
        k4, m4 = direction(prev + ds * k3, s)
        nxt = prev + ds * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
        p[ids] = nxt
        arc[ids] += ds
        weak = m1 | m2 | m3 | m4
        for mask, label in [
            (np.linalg.norm(nxt[:, :2], axis=1) >= rw, "cylinder"),
            (np.abs(nxt[:, 2]) >= z_lim, "axial"),
            (weak, "magnetic_null"),
        ]:
            state[ids[mask]] = label
            stop[ids[mask]] = True
        z0, z1 = s * prev[:, 2], s * nxt[:, 2]
        crossed = ((z0 < 0) & (z1 >= 0)) | ((z0 > 0) & (z1 <= 0))
        take = np.flatnonzero(crossed & ~stop[ids])
        if not len(take):
            continue
        f = z0[take] / (z0[take] - z1[take])
        mid = prev[take] + f[:, None] * (nxt[take] - prev[take])
        outer = np.linalg.norm(mid[:, :2], axis=1) > r_o_sep
        hit = ids[take]
        half[hit[outer & (z0[take] < 0)]] = True
        done = (~outer) & (z0[take] > 0) & half[hit]
        j = hit[done]
        arc[j] -= (1.0 - f[done]) * ds
        dist[j] = np.linalg.norm(mid[done] - start[j], axis=1)
        state[j] = "crossed_inner_plane_again"
        stop[j] = True
    return [
        dict(
            flux_level=float(flux_fraction[i]),
            azimuth_deg=round(float(np.degrees(angle[i])), 4),
            direction=int(sign[i]),
            length_m=float(arc[i]),
            status=str(state[i]),
            distance_mm=float(1000.0 * dist[i]) if np.isfinite(dist[i]) else None,
        )
        for i in range(len(start))
    ]


def _postprocess_long(work: Path, out: Path, g, grid: Grid, active_2d: np.ndarray):
    sys.path.insert(0, str(ROOT / "v1"))
    sys.path.insert(0, str(ROOT / "experiments/05_v6b_smooth_tsc_4us/scripts"))
    from plotfile import read_plot
    import analysis as old_an

    # Inner-leg seed radii from the exact V7 Smooth-SOL equilibrium u(r, 0).
    radii = {}
    for lvl in (0.2, 0.4, 0.6, 0.8):
        radii[lvl] = RS * brentq(lambda x: x * x * float(g.spl.ev(x, 0.0)) / g.M - lvl, 0.0, g.xo)

    # Core 128^3 cube centered at origin for identical core-sphere harmonic projection
    # across all wall radii (P15, P18, F18).
    axis128 = (np.arange(128) - 63.5) * grid.dx
    sp = old_an.Cubic(axis128, rotation=np.eye(3))
    cx = (grid.shape[0] - 128) // 2
    cy = (grid.shape[1] - 128) // 2
    cz = (grid.shape[2] - 128) // 2
    crop = (slice(cx, cx + 128), slice(cy, cy + 128), slice(cz, cz + 128))
    valid_crop = active_2d[cx:cx + 128, cy:cy + 128, None]

    start = {}
    modes, hist, disk_rows, lines_all, refine_rows = [], [], [], [], []
    slices = {}
    phi0 = None

    for k in (0, 3200, 4800, 6400, 8000):
        step, t, ax, f = read_plot(work / f"fields/step{k:06d}", ["Bx", "By", "Bz", "rho"])
        if step != k:
            raise ValueError(f"step mismatch {step} != {k}")
        n = f["rho"] / QE
        data = np.stack([f["Bx"][crop], f["By"][crop], f["Bz"][crop], n[crop]])
        fl = _midplane_flux(f["Bz"], ax, g.rw, grid.dx, order=1, nr=241)
        phi = fl["flux_mWb"]
        if phi0 is None:
            phi0 = phi
        dk = _midplane_flux(f["Bz"], ax, g.rw, grid.dx, order=3, nr=int(round(g.rw * 1000)) + 1)
        disk_rows.append(dict(step=k, ns=k / 2.0, **dk))

        for mm in (0, 25, 50):
            if mm:
                den = gaussian_filter(valid_crop.astype(float), (mm / 10.0, mm / 10.0, 0.0), mode="constant")
                h = gaussian_filter(data * valid_crop, (0.0, mm / 10.0, mm / 10.0, mm / 10.0), mode="nearest") / np.maximum(den, 1e-12)
            else:
                h = data * valid_crop
            for label, val in [("B", sp.magnetic(h[:3])), ("N", sp.scalar(h[3])[None])]:
                if k == 0:
                    start[label, mm] = (val, sp.samples.integral(val))
                init_v, norm = start[label, mm]
                _, delta, _ = sp.transform(val - init_v, norm)
                _, power, _ = sp.transform(val, norm)
                modes.append(dict(
                    step=k, ns=k / 2.0, sigma=mm, field=label,
                    **{f"n{j}": float(delta[j]) for j in range(1, 7)},
                    high=float(np.linalg.norm(delta[3:])),
                    **{f"abs{j}": float(power[j]) for j in range(1, 7)},
                ))

        for ds in ((4.0, 2.0, 1.0, 0.5) if k == 8000 else (4.0, 2.0)):
            tr = _trace_lines(ax, [f["Bx"], f["By"], f["Bz"]], radii, g.rw, grid.dx, ds * 1e-3)
            vals = np.array([r["distance_mm"] if r["distance_mm"] is not None else np.inf for r in tr]).reshape(-1, 2).max(1)
            good = vals[np.isfinite(vals)]
            rec = dict(
                step=k, ns=k / 2.0, ds=ds, complete=int(len(good)),
                both10=int((vals <= 10.0).sum()), both15=int((vals <= 15.0).sum()), both20=int((vals <= 20.0).sum()),
                median=float(np.median(good)) if len(good) else float("nan"),
                p90=float(np.percentile(good, 90)) if len(good) else float("nan"),
            )
            refine_rows.append(rec)
            if ds == 2.0:
                lines_all.extend(dict(step=k, ns=k / 2.0, **r) for r in tr)
                hist.append(dict(
                    **rec, **_principal_axes(n, ax, g.E),
                    flux=phi, retain=float(100.0 * phi / phi0),
                ))

        # Compact 2D slices (midplane z=0 average of central two cells, meridional y=0)
        iz = grid.shape[2] // 2
        iy = grid.shape[1] // 2
        slices[f"mid_Bz_{k}"] = (0.5 * (f["Bz"][:, :, iz - 1] + f["Bz"][:, :, iz])).astype(np.float32)
        slices[f"mid_n_{k}"] = (0.5 * (n[:, :, iz - 1] + n[:, :, iz])).astype(np.float32)
        slices[f"mer_Bz_{k}"] = (0.5 * (f["Bz"][:, iy - 1, :] + f["Bz"][:, iy, :])).astype(np.float32)
        slices[f"mer_n_{k}"] = (0.5 * (n[:, iy - 1, :] + n[:, iy, :])).astype(np.float32)
        print(f"postprocess step={k} phi={phi:.3f} mWb", flush=True)

    slices["x"] = ax[0].astype(np.float32)
    slices["y"] = ax[1].astype(np.float32)
    slices["z"] = ax[2].astype(np.float32)
    np.savez_compressed(out / "slices.npz", **slices)
    _write_csv(out / "modes.csv", modes)
    _write_csv(out / "hist.csv", hist)
    _write_csv(out / "disk.csv", disk_rows)
    _write_csv(out / "lines.csv", lines_all)
    _write_csv(out / "refine.csv", refine_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("gate", "long"))
    parser.add_argument("table", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--allow-large", action="store_true")
    parser.add_argument("--grid", type=int, nargs=3, default=[128, 128, 160])
    args = parser.parse_args()
    grid = Grid(tuple(args.grid), 0.01)
    grid.check(args.allow_large)
    if args.work.resolve().parent != Path("/dev/shm"):
        parser.error("work must reside in /dev/shm")
    g = load_npz(args.table)
    active, n0, n10 = _native_audit(args.work, args.out, g, grid, allow_large=args.allow_large)
    wall_rows, dens_rows = _wall_audit(args.work, args.out, args.mode, grid, g.rw, active)
    verdict = _verdict(args.work, args.out, args.mode, g, grid, n0, n10, wall_rows, dens_rows, allow_large=args.allow_large)
    if args.mode == "long":
        _postprocess_long(args.work, args.out, g, grid, active)
    if not verdict["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

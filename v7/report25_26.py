"""Cross-job complex response, scientific gates and Chinese meeting figures.

Run the first reduction on the staging host with results/<case>/harmonics.npz.
Transfer results/compact plus the modal references and receipts. A repeat
reduction needs no Cartesian data or temporary spatial coefficient files.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import os
from pathlib import Path

if __name__ == "__main__":
    for _lib in ("OMP", "OPENBLAS", "MKL"):
        os.environ[_lib + "_NUM_THREADS"] = "1"

import numpy as np

from . import harmonics as h
from . import storage
from .analysis25_26 import (CASES, GRID, PAIRS, SW, TARGET, check_root, publish, save_csv,
                            save_json, schedule)
from .baselines import load_baseline
from .campaign_types import EXP25, EXP26

TIME = np.array(schedule(25, "C0").snapshot_steps)/2000
PRIMARY = "cylinder_B_50"


def _coordinates(delta, initial, template, w, field):
    """One instant, shape (job, component, point, order).

    QR is per order and parity. R is the exact set of coordinates in a
    shared orthonormal basis. No singular values are discarded. Store both
    changes and initial states, since the basis can vary between frames.
    These coordinates support same-frame spatial products, not point samples.
    """
    vectors = np.concatenate((template[None], delta, initial))
    if not np.array_equal(w, w[::-1]) or len(w) % 2:
        raise ValueError("reflection weights")
    size = len(w)//2
    signs = np.array(h.SIGNS[field])[None, :, None, None]
    pos = vectors[:, :, size:]
    neg = vectors[:, :, size-1::-1]*signs
    scale = np.sqrt(.5*w[size:, None])
    factors = []
    for sign in (1, -1):
        b = ((pos + sign*neg)*scale).transpose(3, 0, 1, 2).reshape(8, len(vectors), -1)
        # Columns represent the template and the two sets of job fields.
        a = b.swapaxes(1, 2)
        r = np.linalg.qr(a, mode="r")
        # Verify the complex Gram matrix for every job and every order.
        gram = a.conj().swapaxes(1, 2) @ a
        err = abs(gram - r.conj().swapaxes(1, 2) @ r)
        norms = np.sqrt(np.maximum(0., np.diagonal(gram, axis1=1, axis2=2).real))
        if np.any(err > 1e-11 * norms[:, :, None]*norms[:, None, :]):
            raise ArithmeticError("compact coordinate verification failed")
        factors.append(r.transpose(2, 1, 0))
    return np.stack(factors, axis=1)  # job, parity, coordinate, n


def _references(base):
    paths, modes = {}, {}
    for n, parity in TARGET.items():
        matches = list(base.rglob(f"modes/{n}{parity[0]}_tied_std_n32.npz"))
        if not matches:
            matches = [p for p in base.rglob("modes/*.npz")
                       if _reference_matches(h.load_mode(p), n, parity)]
        if len(matches) != 1:
            raise ValueError(f"expected one tied/std 21x32 reference for {n}{parity}")
        paths[n] = matches[0]
        modes[n] = h.load_mode(paths[n])
        if not _reference_matches(modes[n], n, parity):
            raise ValueError(f"incorrect mode in {paths[n]}")
    return modes, {str(n): storage.digest(p) for n, p in paths.items()}


def _reference_matches(m, n, parity):
    return ((m.n, m.parity, m.wall_bc, m.closure, m.nr, m.nz, m.baseline_sha)
            == (n, parity, "tied", "std", 21, 32, SW["sha256"]))


def _sources(base):
    paths = {}
    for p in base.rglob("harmonics.npz"):
        if p.is_relative_to(base / "results/compact"):
            continue
        with np.load(p, allow_pickle=False) as f:
            case = f["case"].item()
            if case in paths or case not in CASES:
                raise ValueError(f"ambiguous job {case}")
            paths[case] = p
    if paths and set(paths) != set(CASES):
        raise ValueError(f"missing jobs {sorted(set(CASES)-paths.keys())}")
    return paths


def _compact(paths, modes, hashes):
    from .linear import V7Equilibrium

    eq = V7Equilibrium(load_baseline("V7-SW"))
    grids = dict(cylinder=h.Quadrature.cylinder(eq, GRID.shape), core=h.Quadrature.core(GRID.shape))
    steps = schedule(25, "C0").snapshot_steps
    jobs, active = {}, None
    digest = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode())
    for case in CASES:
        path = paths[case]
        digest.update(storage.digest(path).encode())
        stability = json.loads(path.with_name("stability.json").read_text())
        if stability["case"] != case or stability["baseline_sha"] != SW["sha256"]:
            raise ValueError(f"incompatible stability receipt {case}")
        with np.load(path, allow_pickle=False) as f:
            if active is None:
                active = f["active"]
            for k, v in dict(steps=steps, shape=GRID.shape, dx=GRID.dx, sigmas=h.SIGMAS,
                             active=active, baseline_sha=SW["sha256"],
                             **{key+"_w": q.w for key, q in grids.items()}).items():
                if not np.array_equal(f[k], v):
                    raise ValueError(f"job geometry mismatch {case}/{k}")
        jobs[case] = dict(case=case, steps=steps, sigmas=h.SIGMAS, baseline_sha=SW["sha256"],
                          stability=json.dumps(stability), mode_sha=json.dumps(hashes))
    models = {n: h.templates(mode, eq, active, grids) for n, mode in modes.items()}
    for job in jobs.values():
        job["basis_sha"] = digest.hexdigest()
    for name, q in grids.items():
        for mm in h.SIGMAS:
            arrays = []
            for case in CASES:
                with np.load(paths[case], allow_pickle=False) as f:
                    a = f[f"{name}_{mm}"]
                    if a.shape != (len(steps), 4, len(q.w), 8) or not np.isfinite(a).all():
                        raise ValueError(f"invalid spatial coefficients {case}")
                    arrays.append(a)
            for field, sl in (("B", slice(3)), ("N", slice(3, 4))):
                key = f"{name}_{field}_{mm}"
                init = np.stack([a[0, sl] for a in arrays])
                template = np.zeros_like(init[0])
                if field == "B":
                    for n in models:
                        template[..., n-1] = models[n][name, mm]
                frames = []
                for i in range(len(steps)):
                    delta = np.stack([a[i, sl] for a in arrays]) - init
                    frames.append(_coordinates(delta, init, template, q.w, field))
                coords = np.stack(frames)
                jobs["C0"]["template_" + key] = coords[:, 0].copy()
                for j, case in enumerate(CASES, 1):
                    jobs[case][key] = coords[:, j].copy()
                    jobs[case]["initial_" + key] = coords[:, j+len(CASES)].copy()
    return jobs


def _archive(folder, jobs):
    for case, data in jobs.items():
        buf = io.BytesIO()
        np.savez_compressed(buf, **data)
        dest = folder / case / "harmonics.npz"
        publish(dest, buf.getvalue(), root=folder)
        with np.load(dest, allow_pickle=False) as f:
            for k, v in data.items():
                if not np.array_equal(f[k], v):
                    raise ValueError(f"compact readback {case}/{k}")


def _load_compact(folder, hashes):
    jobs = {}
    for case in CASES:
        with np.load(folder / case / "harmonics.npz", allow_pickle=False) as f:
            job = jobs[case] = dict(f)
            if (f["case"].item() != case or json.loads(f["mode_sha"].item()) != hashes
                    or f["baseline_sha"].item() != SW["sha256"]
                    or not np.array_equal(f["steps"], TIME*2000)):
                raise ValueError(f"incompatible compact receipt {case}")
    if len({str(j["basis_sha"]) for j in jobs.values()}) != 1:
        raise ValueError("mixed orthonormal bases")
    return jobs


def _ratio(x, y):
    return x/y if y else None


def _snr(x, y):
    # A nonzero noiseless signal is unbounded. Cap only for finite CSV/JSON.
    return min(x/max(y, np.finfo(float).tiny**.5), 1e99) if x else 0.


def _growth_difference(a, b):
    if a is None or b is None or max(a, b) <= 0:
        return None
    return abs(a-b)/max(a, b)


def _unit(a, b):
    den = np.linalg.norm(a)*np.linalg.norm(b)
    return np.vdot(a, b)/den if den else None


def _channel(data, template, field, nmode, ivp, name, mm):
    """All signals already have their own t=0 subtracted in the spatial basis."""
    signals = {key: h.response(data[p], data[m], eps) for key, (p, m, n, eps) in PAIRS.items()}
    norms = {key: np.sqrt(np.sum(abs(v)**2, axis=(1, 2))) for key, v in signals.items()}
    rows, summaries, overlaps = [], [], []
    bg = np.sqrt(np.mean([norms[k][:, [2, 4, 5, 6]]**2 for k in ("C", "S")], axis=(0, 2)))
    for key, (p, m, n, eps) in PAIRS.items():
        info = dict(domain=name, field=field, sigma=mm, pair=key, n=n, parity=TARGET[n])
        response = signals[key][..., n-1]
        amp = norms[key][:, n-1]
        even_order = ((data[p][..., n-1] + data[m][..., n-1])/2 - data["C0"][..., n-1])
        others = norms[key][:, [2, 4, 5, 6]] if n == 4 else np.delete(norms[key], n-1, axis=1)
        noise = np.sqrt(np.mean(others**2, axis=1))
        series, projected = [], []
        for i, t in enumerate(TIME):
            r = response[i]
            target = 0 if TARGET[n] == "even" else 1
            power = amp[i]**2
            part = np.sum(abs(r[target])**2)
            snr = (_snr(min(norms["C"][i, 3], norms["S"][i, 3]), bg[i])
                   if key in ("C", "S") else _snr(amp[i], noise[i]))
            row = dict(**info, time_us=t, amplitude=amp[i], snr=snr,
                       n4_ratio=_ratio(norms[key][i, 3], amp[i]) if n != 4 else None,
                       parity_fraction=_ratio(part, power),
                       even_order=_ratio(np.linalg.norm(even_order[i]), eps*amp[i]))
            if key == "C":
                s = signals["S"][i, ..., 3]
                z = _unit(r, s)
                row.update(angle_deg=(-np.angle(z, deg=True)/4) % 90 if z is not None else None,
                           overlap=abs(z) if z is not None else None,
                           fixed_alignment=(1j*z).real if z is not None else None,
                           rotation_error=_ratio(np.linalg.norm(r-1j*s), amp[i]),
                           half_error=_ratio(np.linalg.norm(signals["half"][i, ..., 3]-r), amp[i]))
            if field == "B":
                model = template[i, ..., n-1]
                if not np.linalg.norm(model):
                    raise ValueError("missing template")
                metrics = h.overlap_metrics(_unit(model, r), power, part)
                overlaps.append(dict(**info, time_us=t, **metrics))
                projected.append(metrics["projected"])
                row.update(C_abs=metrics["C_abs"], projected=metrics["projected"])
            series.append(row)
        rows.extend(series)
        log, late = h.log_fit(TIME, amp), h.log_fit(TIME, amp, 1.2)
        summary = dict(**info, log_slope=log["slope"], log_r2=log["r2"], efolds=log["efolds"],
                       historical=log["historical"], late_log_slope=late["slope"], late_r2=late["r2"])
        if field == "B":
            fit = h.fit_sinh(TIME, projected)
            summary.update(**fit, gamma_mhd=nmode[n].gamma_us, gamma_ivp=ivp.get(n),
                           gamma_vs_mhd=None if fit["gamma"] is None else fit["gamma"]/nmode[n].gamma_us-1)
        summaries.append(summary)
    verdict = _gates(rows, summaries, field)
    return rows, summaries, overlaps, verdict


def _gates(rows, summaries, field):
    def every(pair, col, test, start=.4):
        values = [r[col] for r in rows if r["pair"] == pair and r["time_us"] >= start]
        return bool(values and all(v is not None and test(v) for v in values))

    by = {r["pair"]: r for r in summaries}
    log_diff = _growth_difference(by["C"]["log_slope"], by["S"]["log_slope"])
    out = dict(phase=every("C", "angle_deg", lambda v: abs(v-22.5) <= 3),
               overlap=every("C", "overlap", lambda v: v >= .95),
               fixed_alignment=every("C", "fixed_alignment", lambda v: v >= .95),
               half_amplitude=every("C", "half_error", lambda v: v <= .1),
               log_difference=log_diff, log_agreement=log_diff is not None and log_diff <= .1,
               historical=all(by[k]["historical"] for k in ("C", "S")),
               contamination={k: every(k, "even_order", lambda v: v <= .1) for k in PAIRS},
               parity={k: every(k, "parity_fraction", lambda v: v >= .90, 1.2) for k in PAIRS},
               detection={k: every(k, "snr", lambda v: v >= 10) if k in ("C", "S")
                          else every(k, "snr", lambda v: v >= 5, 1.2) for k in PAIRS if k != "half"})
    out["rotation"] = all(out[k] for k in ("phase", "overlap", "fixed_alignment"))
    out["linearity"] = out["half_amplitude"] and all(out["contamination"][k] for k in ("C", "S", "half"))
    if field == "B":
        diff = _growth_difference(by["C"]["gamma"], by["S"]["gamma"])
        out.update(structure={k: every(k, "C_abs", lambda x: x >= .95, 2.) for k in PAIRS},
                   growth_identified={k: by[k]["resolved"] for k in PAIRS},
                   sinh_difference=diff, sinh_agreement=diff is not None and diff <= .1)
    return out


def reduce_exp25(exp25_dir=EXP25, *, figures=True):
    base = check_root(exp25_dir, 25)
    results = base / "results"
    folder = results / "compact"
    modes, hashes = _references(base)
    paths = _sources(base)
    jobs = _compact(paths, modes, hashes) if paths else _load_compact(folder, hashes)
    ivp = {}
    if (results / "ivp.csv").exists():
        for r in sorted(storage.read_csv(results / "ivp.csv"), key=lambda x: -x["dt_tau"]):
            if r["final"] and r["baseline_sha"] == SW["sha256"] and r["parity"] == TARGET[r["n"]]:
                ivp[r["n"]] = r["gamma_us"]
    rows, summaries, overlaps, gates = [], [], [], {}
    for name in ("cylinder", "core"):
        for field in ("B", "N"):
            for mm in h.SIGMAS:
                key = f"{name}_{field}_{mm}"
                values = {case: job[key] for case, job in jobs.items()}
                r, s, o, gate = _channel(values, jobs["C0"]["template_"+key], field,
                                         modes, ivp, name, mm)
                rows.extend(r)
                summaries.extend(s)
                overlaps.extend(o)
                gates[key] = gate
    checks = {k: json.loads(str(v["stability"]))["passed"] for k, v in jobs.items()}
    primary = gates[PRIMARY]
    verdict = dict(primary=PRIMARY, baseline_sha=SW["sha256"], numerical_integrity=all(checks.values()),
                   jobs=checks, rotation=primary["rotation"], amplitude_linearity=primary["linearity"],
                   mode_detection=primary["detection"], structure_agreement=primary["structure"],
                   target_parity=primary["parity"], growth_identification=primary["growth_identified"],
                   fitted_growth_agreement=primary["sinh_agreement"],
                   log_growth_agreement=primary["log_agreement"], channels=gates)
    if paths:
        _archive(folder, jobs)
    verdict["compact_bytes"] = {k: (folder / k / "harmonics.npz").stat().st_size for k in jobs}
    # Only the staging host holds the temporary Cartesian-projection packs.
    # The local archive consists of compact/, the reference runs and reports.
    limit_root = None if paths else base
    for name, table in (("response", rows), ("summary", summaries), ("mhd_overlap", overlaps)):
        save_csv(results / (name + ".csv"), table, limit_root)
    save_json(results / "verdict.json", verdict, limit_root)
    if figures:
        _figures25(base, rows, summaries, overlaps, limit_root)
    staging = {p.parent for p in paths.values()}
    permanent = sum(p.stat().st_size for p in base.rglob("*") if p.is_file()
                    and not any(p.is_relative_to(d) for d in staging))
    storage.budget(permanent, 0)
    return verdict


def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    candidates = ("Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC",
                  "SimHei", "SimSun", "WenQuanYi Zen Hei", "PingFang SC", "Noto Sans CJK JP")
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    font = next((s for s in candidates if s in fonts), None)
    if font is None:
        raise RuntimeError("Chinese figures require an installed CJK font (e.g. Noto Sans CJK SC)")
    plt.rcParams.update({"font.family": [font, "DejaVu Sans"], "font.size": 10,
                         "axes.unicode_minus": False, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.titleweight": "bold",
                         "axes.titlepad": 10, "axes.labelcolor": "#233c51",
                         "text.color": "#183449", "axes.edgecolor": "#98a9b4",
                         "legend.frameon": False, "legend.fontsize": 9,
                         "axes.prop_cycle": matplotlib.cycler(color=COLORS)})
    return plt


COLORS = ["#155486", "#D2632E", "#0D837A", "#8057A4", "#B33654", "#536979"]


def _finish(plt, fig, base, name, root):
    buf = io.BytesIO()
    fig.savefig(buf, dpi=190, format="png", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    publish(base / "fig" / (name+".png"), buf.getvalue(), root=root)


def _panel(ax, title, ylabel, end=2.4):
    ax.set(title=title, ylabel=ylabel, xlabel="时间 (μs)", xlim=(0, end))
    ax.grid(axis="y", alpha=.22)
    ax.legend(loc="best", ncol=2)


def _figures25(base, rows, summaries, overlaps, root):
    plt = _style()
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    fig.suptitle("V7-SW   |   四阶磁扰动的旋转与线性响应", fontsize=16)
    for mm in (50, 25, 0):
        sub = [r for r in rows if r["pair"] == "C" and r["domain"] == "cylinder"
               and r["field"] == "B" and r["sigma"] == mm and r["time_us"] >= .4]
        for ax, key in zip(axes.flat, ("angle_deg", "fixed_alignment", "snr", "half_error")):
            ax.plot([r["time_us"] for r in sub], [r[key] for r in sub], ".-", label=f"{mm} mm")
    axes[0, 0].axhspan(19.5, 25.5, color=COLORS[2], alpha=.10)
    axes[1, 0].set_yscale("log")
    for ax, title, units, gate in zip(axes.flat,
            ("正交相位", "固定相位对齐", "四阶信噪比", "半幅响应相对误差"),
            ("角度 (°)", "实部", "幅值比", "相对误差"), (22.5, .95, 10, .10)):
        ax.axhline(gate, color="#536979", lw=1, ls="--")
        _panel(ax, title, units)
    _finish(plt, fig, base, "rotation", root)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    fig.suptitle("V7-SW   |   闭合磁通区的模态结构与增长率   ·   50 mm", fontsize=15)
    for j, key in enumerate(("M1", "M2", "M3", "C")):
        sub = [r for r in overlaps if r["domain"] == "cylinder" and r["sigma"] == 50
               and r["pair"] == key]
        label = f"n = {j+1} " + ("奇" if j == 0 else "偶")
        for ax, col in zip(axes.flat, ("C_abs", "parity_fraction", "projected")):
            ax.plot(TIME, [r[col] for r in sub], ".-", label=label)
        fit = next(r for r in summaries if r["domain"] == "cylinder" and r["field"] == "B"
                   and r["pair"] == key and r["sigma"] == 50)
        if fit["gamma"] is not None:
            axes[1, 0].plot(TIME, fit["scale"] * h.sinh_curve(TIME, fit["gamma"]),
                            "--", lw=1, color=COLORS[j])
        for off, col, marker, color, desc in (
                (-.20, "gamma_mhd", "D", COLORS[0], "理想 MHD"),
                (0., "gamma", "o", COLORS[1], "双曲正弦拟合"),
                (.20, "late_log_slope", "^", COLORS[2], "后期对数斜率")):
            axes[1, 1].plot(j+1+off, fit[col] if fit[col] is not None else np.nan, marker,
                            color=color, mfc="none" if col == "gamma" and not fit["resolved"] else color,
                            label=desc if j == 0 else None)
    for ax, title, unit, level in zip(axes.flat, ("磁场模板重叠", "目标奇偶性占比", "投影幅值与拟合曲线"),
                                      ("|C|", "功率占比", "投影范数 (T m$^{3/2}$)"), (.95, .90, None)):
        if level:
            ax.axhline(level, ls="--", color="#6d7981", lw=1)
        _panel(ax, title, unit)
    axes[1, 1].set(title="增长率比较（空心点表示未分辨）", xticks=[1, 2, 3, 4],
                   xlabel="环向阶数 n", ylabel="增长率 (μs$^{-1}$)")
    axes[1, 1].legend()
    _finish(plt, fig, base, "mhd_response", root)


def _trend26(plt, base, modes, rates):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    fig.suptitle("V7-SW   |   核心球内的磁场与密度扰动   ·   25 mm", fontsize=15)
    for j, field in enumerate(("B", "N")):
        for parity, style in (("total", "-"), ("even", "--"), ("odd", ":")):
            sub = [r for r in modes if r["field"] == field and r["sigma"] == 25 and r["parity"] == parity]
            for k, n in enumerate((1, 2, 3, 4)):
                axes[0, j].plot([r["ns"]/1000 for r in sub], [r[f"n{n}"] or np.nan for r in sub],
                                style, color=COLORS[k], label=f"n = {n}" if parity == "total" else None)
        axes[0, j].set_yscale("log")
        _panel(axes[0, j], ("磁场" if j == 0 else "密度")+"（实线总量，虚线偶，点线奇）", "扰动幅值 (%)", 8)
        for k, n in enumerate((1, 2, 3, 4)):
            pts = [r for r in rates if r["field"] == field and r["parity"] == "total"
                   and r["sigma"] == 25 and r["component"] == f"n{n}" and r["fit5_per_us"] is not None]
            axes[1, j].plot([r["end_us"] for r in pts],
                            [np.nan if r["fit5_noise"] else r["fit5_per_us"] for r in pts],
                            ".-", color=COLORS[k], label=f"n = {n}")
        axes[1, j].axhline(0, lw=.8, color="grey")
        _panel(axes[1, j], "五帧对数斜率（略去噪声主导窗口）", "有效增长率 (μs$^{-1}$)", 8)
    _finish(plt, fig, base, "modes_rates", base)


def _history26(plt, base, hist, disk, cross):
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    fig.suptitle("V7-SW   |   磁通保持、场线回归与首次越限", fontsize=16)
    t = [r["ns"]/1000 for r in hist]
    for pts, style, label in ((hist, "-", "线性插值"), (disk, "--", "独立三次插值")):
        axes[0, 0].plot(t, [r["retain"] for r in pts], style, label=label)
    axes[0, 0].axhline(99, color="grey", ls=":")
    _panel(axes[0, 0], "中平面俘获磁通", "保持率 (%)", 8)
    for n in (10, 15, 20):
        axes[0, 1].plot(t, [r[f"both{n}"] for r in hist], label=f"≤ {n} mm")
    axes[0, 1].axhline(58, color="grey", ls=":")
    _panel(axes[0, 1], "双向回归达标的种子数", "种子数（共 64 个）", 8)
    for key, label in (("median", "中位数"), ("p90", "第 90 百分位")):
        axes[1, 0].plot(t, [r[key] for r in hist], label=label)
    _panel(axes[1, 0], "双向完成时的较大回归距离", "距离 (mm)", 8)
    ax = axes[1, 1]
    labels = []
    for i, r in enumerate(cross):
        key = r["signal"]
        label = "磁通损失" if key == "flux_loss" else "B₄ "+key.split("_")[1]+" mm"
        labels.append(f"{label}   {r['threshold_pct']}%")
        if r["right_censored"]:
            ax.plot(8, i, ">", color=COLORS[1])
        else:
            ax.hlines(i, r["last_below_us"] or 0, r["first_observed_us"], color=COLORS[2], lw=3)
            if r["estimate_us"] is not None:
                ax.plot(r["estimate_us"], i, "o", color=COLORS[0], ms=5)
    ax.set(yticks=range(len(labels)), yticklabels=labels, xlim=(0, 8.3), xlabel="时间 (μs)",
           title="首次越限（右三角表示右删失）")
    ax.invert_yaxis()
    ax.grid(axis="x", alpha=.2)
    _finish(plt, fig, base, "lifetime", base)


def _gallery(plt, base, path):
    fig, axes = plt.subplots(4, 5, figsize=(13, 9), layout="constrained")
    fig.suptitle("V7-SW   |   中平面和子午面的演化", fontsize=16)
    with np.load(path, allow_pickle=False) as f:
        x, y, z = (f[k] for k in "xyz")
        for step in schedule(26).snapshot_steps:
            for plane in ("mid", "mer"):
                for field in ("n", "Bz"):
                    a = f[f"{plane}_{field}_{step}"]
                    shape = (len(x), len(y) if plane == "mid" else len(z))
                    if a.shape != shape or a.dtype != np.float32 or not np.isfinite(a).all():
                        raise ValueError(f"invalid slices at {step}")
        for i, key in enumerate(("mid_n", "mer_n", "mid_Bz", "mer_Bz")):
            mid, density = key.startswith("mid"), key.endswith("_n")
            horizontal, vertical = (x, y) if mid else (z, x)
            vmax = max(float(np.max(abs(f[f"{key}_{k}"]))) for k in schedule(26).snapshot_steps)
            vmax *= 1e-21 if density else 1.
            for j, us in enumerate(range(0, 9, 2)):
                ax = axes[i, j]
                a = f[f"{key}_{us*2000}"] * (1e-21 if density else 1.)
                im = ax.pcolormesh(horizontal, vertical, a.T if mid else a, shading="auto",
                                   cmap="inferno" if density else "RdBu_r",
                                   vmin=0. if density else -vmax, vmax=vmax, rasterized=True)
                ax.set_aspect("equal")
                if not i:
                    ax.set_title(f"{us} μs")
                if not j:
                    ax.set_ylabel("y (m)" if mid else "x (m)")
                else:
                    ax.set_yticks([])
                if i >= 2:
                    ax.set_xlabel("x (m)" if mid else "z (m)")
                else:
                    ax.set_xticks([])
            fig.colorbar(im, ax=axes[i], shrink=.8,
                         label="密度 ($10^{21}$ m$^{-3}$)" if density else "$B_z$ (T)")
    _finish(plt, fig, base, "slices", base)


def report_exp26(exp26_dir=EXP26):
    base = check_root(exp26_dir, 26)
    storage.budget(storage.footprint(base), 0)
    locations = [p.parent for p in base.rglob("modes.csv") if (p.parent / "verdict.json").exists()]
    if len(locations) != 1:
        raise ValueError("expected a single Exp 26 results directory")
    folder, = locations
    verdict = json.loads((folder / "verdict.json").read_text())
    tables = {name: storage.read_csv(folder / (name+".csv"))
              for name in ("modes", "hist", "disk", "crossings", "rates", "lines", "refine", "wall")}
    for name, count in dict(modes=594, hist=33, disk=33, crossings=9, lines=4224, refine=68, wall=161).items():
        if len(tables[name]) != count:
            raise ValueError(f"wrong row count in {name}")
    plt = _style()
    with plt.rc_context():
        _trend26(plt, base, tables["modes"], tables["rates"])
        _history26(plt, base, tables["hist"], tables["disk"], tables["crossings"])
        _gallery(plt, base, folder / "slices.npz")
    size = storage.footprint(base)
    storage.budget(size, 0)
    return dict(bytes=size, passed=verdict["passed"], lifetime=verdict["lifetime"],
                replay=verdict["replay"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("experiment", choices=("exp25", "exp26"))
    p.add_argument("directory", type=Path, nargs="?")
    p.add_argument("--no-figures", action="store_true", help="Exp 25 staging host without CJK fonts")
    args = p.parse_args()
    if args.experiment == "exp25":
        verdict = reduce_exp25(args.directory or EXP25, figures=not args.no_figures)
    else:
        verdict = report_exp26(args.directory or EXP26)
    print(json.dumps(verdict, default=lambda v: v.item(), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()

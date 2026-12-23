"""Local Exp 24 aggregation, Hill-vs-V7 comparison, and figure generation.

No scripts live inside experiments/24_v7_warpx_3d_calibration/; run via:
    python -B -m v7.report24
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .legacy import ROOT
from .storage import _LIMIT, check_rss

EXP24 = ROOT / "experiments/24_v7_warpx_3d_calibration"
RES24 = EXP24 / "results"
FIG24 = EXP24 / "fig"

V7_CASES = [
    ("P18", "P18_fixed_shaped_b70", 0.460, "zero-1509054", "gate-1509429", "long-1509539"),
    ("P15", "P15_fixed_shaped_b70", 0.521894377364455, "zero-1509053", "gate-1509427", "long-1509538"),
    ("F18", "F18_fixed_shaped_b70", 0.720, "zero-1509187", "gate-1509431", "long-1509540"),
]


def _read_csv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _load_exp23_meta():
    sel = json.loads((ROOT / "experiments/23_v7_gs_sol_linear_benchmark/results/selected.json").read_text(encoding="utf-8"))
    spec = _read_csv(ROOT / "experiments/23_v7_gs_sol_linear_benchmark/results/spectrum.csv")
    lin = {}
    for r in spec:
        if r["closure"] == "std" and r["wall_bc"] == "tied" and int(r["n"]) == 4:
            lin[(r["id"], r["parity"])] = float(r["gamma_tau"])
    return sel["selected"], lin


def _load_hill_refs():
    """Read audited historical Hill E=1.5 4us metrics directly from Exp 15/18/19."""
    refs = {}
    # Exp 15 (PEC Rw=0.522) and Exp 18 (Close-wall PEC Rw=0.460)
    m18 = _read_csv(ROOT / "experiments/18_v6_pec_e15_close_wall_mirror_4us/results/all_modes.csv")
    h18 = _read_csv(ROOT / "experiments/18_v6_pec_e15_close_wall_mirror_4us/results/all_history.csv")
    g18 = _read_csv(ROOT / "experiments/18_v6_pec_e15_close_wall_mirror_4us/results/growth.csv")
    for key, tag, rw, tau in [
        ("Exp18_Hill_PEC046", "Near", 0.460, 1.057857829508185),
        ("Exp15_Hill_PEC052", "PEC", 0.521894377364455, 1.0596659146023102),
    ]:
        h4 = [r for r in h18 if r["case"] == tag and float(r["ns"]) == 4000.0][0]
        m25 = [r for r in m18 if r["case"] == tag and r["field"] == "B" and int(float(r["sigma"])) == 25 and float(r["ns"]) == 4000.0][0]
        m50 = [r for r in m18 if r["case"] == tag and r["field"] == "B" and int(float(r["sigma"])) == 50 and float(r["ns"]) == 4000.0][0]
        gp25 = [r for r in g18 if r["case"] == tag and r["field"] == "B" and int(float(r["sigma"])) == 25 and r["component"] == "n4" and r["window"] == "physical"][0]
        gp50 = [r for r in g18 if r["case"] == tag and r["field"] == "B" and int(float(r["sigma"])) == 50 and r["component"] == "n4" and r["window"] == "physical"][0]
        refs[key] = dict(
            case=key, family="Hill", rw_m=rw, tau_us=tau,
            flux0_mWb=float([r for r in h18 if r["case"] == tag and float(r["ns"]) == 0.0][0]["flux"]),
            flux4_mWb=float(h4["flux"]), retain_pct=float(h4["retain"]),
            both10=int(float(h4["both10"])), both15=int(float(h4["both15"])), both20=int(float(h4["both20"])),
            median_mm=float(h4["median"]), p90_mm=float(h4["p90"]), tilt_deg=float(h4["major_tilt_deg"]),
            B_n4_25_pct=float(m25["n4"]), B_n4_50_pct=float(m50["n4"]),
            gamma4_phys_25=float(gp25["gamma_per_us"]), gamma4_tau_phys_25=float(gp25["gamma_tau"]),
            gamma4_phys_50=float(gp50["gamma_per_us"]), gamma4_tau_phys_50=float(gp50["gamma_tau"]),
        )

    # Exp 19 (Periodic E=1.5 Hill)
    m19 = _read_csv(ROOT / "experiments/19_v6_periodic_e15_tsc_4us/results/Long_modes.csv")
    h19 = _read_csv(ROOT / "experiments/19_v6_periodic_e15_tsc_4us/results/Long_hist.csv")
    tau19 = 1.0703
    h19_0 = [r for r in h19 if float(r["ns"]) == 0.0][0]
    h19_4 = [r for r in h19 if float(r["ns"]) == 4000.0][0]
    def _m19(ns, sig):
        return float([r for r in m19 if r["field"] == "B" and int(float(r["sigma"])) == sig and float(r["ns"]) == ns][0]["n4"])
    g25 = float(np.log(_m19(4000.0, 25) / _m19(2400.0, 25)) / 1.6)
    g50 = float(np.log(_m19(4000.0, 50) / _m19(2400.0, 50)) / 1.6)
    refs["Exp19_Hill_PerE15"] = dict(
        case="Exp19_Hill_PerE15", family="Hill", rw_m=0.800, tau_us=tau19,
        flux0_mWb=float(h19_0["flux"]), flux4_mWb=float(h19_4["flux"]), retain_pct=float(h19_4["retain"]),
        both10=int(float(h19_4["both10"])), both15=int(float(h19_4["both15"])), both20=int(float(h19_4["both20"])),
        median_mm=float(h19_4["median"]), p90_mm=float(h19_4["p90"]), tilt_deg=float(h19_4["major_tilt_deg"]),
        B_n4_25_pct=_m19(4000.0, 25), B_n4_50_pct=_m19(4000.0, 50),
        gamma4_phys_25=g25, gamma4_tau_phys_25=g25 * tau19,
        gamma4_phys_50=g50, gamma4_tau_phys_50=g50 * tau19,
    )
    return refs


def build_summary():
    FIG24.mkdir(parents=True, exist_ok=True)
    sel23, lin23 = _load_exp23_meta()
    refs = _load_hill_refs()

    # Common Alfvén window across all 6 cases (max tau = F18 1.1857, min tau = Exp18 1.0579)
    all_taus = [sel23[c]["tau_us"] for c, *_ in V7_CASES] + [v["tau_us"] for v in refs.values()]
    alf_lo = 2.4 / min(all_taus)
    alf_hi = 4.0 / max(all_taus)

    rows = []
    v7_data = {}
    for case, cid, rw, zdir, gdir, ldir in V7_CASES:
        ld = RES24 / case / ldir
        v = json.loads((ld / "verdict.json").read_text(encoding="utf-8"))
        gv = json.loads((RES24 / case / gdir / "verdict.json").read_text(encoding="utf-8"))
        zv = json.loads((RES24 / case / zdir / "zero.json").read_text(encoding="utf-8"))
        modes = _read_csv(ld / "modes.csv")
        hist = _read_csv(ld / "hist.csv")
        tau = sel23[case]["tau_us"]
        v7_data[case] = dict(verdict=v, gate=gv, zero=zv, modes=modes, hist=hist, tau=tau, ld=ld)

        h0 = hist[0]
        h4 = hist[-1]

        def rate(field, sig, t0, t1):
            pts = [r for r in modes if r["field"] == field and int(float(r["sigma"])) == sig and float(r["ns"]) >= 2400.0]
            xs = np.array([float(r["ns"]) * 1e-3 for r in pts])
            ys = np.array([float(r["n4"]) for r in pts])
            a, b = np.exp(np.interp([t0, t1], xs, np.log(ys)))
            return float(np.log(b / a) / (t1 - t0))

        def amp4(field, sig):
            return float([r for r in modes if r["field"] == field and int(float(r["sigma"])) == sig and float(r["ns"]) == 4000.0][0]["n4"])

        g25_p = rate("B", 25, 2.4, 4.0)
        g50_p = rate("B", 50, 2.4, 4.0)
        g25_a = rate("B", 25, alf_lo * tau, alf_hi * tau)
        g50_a = rate("B", 50, alf_lo * tau, alf_hi * tau)
        gN25_p = rate("N", 25, 2.4, 4.0)

        rows.append(dict(
            case=f"V7_{case}_SOL70", family="Smooth-SOL", rw_m=rw, tau_us=tau,
            loader=zv["loader"], grid="x".join(map(str, zv["grid"])), particles=zv["count"],
            zero_passed=zv["passed"], gate_passed=gv["passed"], long_passed=v["passed"],
            force_rel_0_pct=100.0 * v["force_rel_0"], E_peak_MVm=v["E_peak"] * 1e-6,
            heating_pct=v["energy_final_pct"], fluid_min_1e20=v["fluid_min"] * 1e-20,
            flux0_mWb=float(h0["flux"]), flux4_mWb=float(h4["flux"]), retain_pct=float(h4["retain"]),
            both10=int(float(h4["both10"])), both15=int(float(h4["both15"])), both20=int(float(h4["both20"])),
            median_mm=float(h4["median"]), p90_mm=float(h4["p90"]), tilt_deg=float(h4["major_tilt_deg"]),
            B_n4_25_pct=amp4("B", 25), B_n4_50_pct=amp4("B", 50), N_n4_25_pct=amp4("N", 25),
            gamma4_phys_25=g25_p, gamma4_tau_phys_25=g25_p * tau,
            gamma4_phys_50=g50_p, gamma4_tau_phys_50=g50_p * tau,
            gamma4_alf_25=g25_a, gamma4_tau_alf_25=g25_a * tau,
            gamma4_alf_50=g50_a, gamma4_tau_alf_50=g50_a * tau,
            gammaN4_phys_25=gN25_p,
            lin23_n4_even_tau=lin23[(cid, "even")], lin23_n4_odd_tau=lin23[(cid, "odd")],
            lin23_n4_even_us=lin23[(cid, "even")] / tau, lin23_n4_odd_us=lin23[(cid, "odd")] / tau,
        ))

    for k in ("Exp18_Hill_PEC046", "Exp15_Hill_PEC052", "Exp19_Hill_PerE15"):
        r = refs[k]
        rows.append(dict(
            case=r["case"], family=r["family"], rw_m=r["rw_m"], tau_us=r["tau_us"],
            loader="legacy", grid="", particles="",
            zero_passed="", gate_passed="", long_passed=True,
            force_rel_0_pct="", E_peak_MVm="", heating_pct="", fluid_min_1e20="",
            flux0_mWb=r["flux0_mWb"], flux4_mWb=r["flux4_mWb"], retain_pct=r["retain_pct"],
            both10=r["both10"], both15=r["both15"], both20=r["both20"],
            median_mm=r["median_mm"], p90_mm=r["p90_mm"], tilt_deg=r["tilt_deg"],
            B_n4_25_pct=r["B_n4_25_pct"], B_n4_50_pct=r["B_n4_50_pct"], N_n4_25_pct="",
            gamma4_phys_25=r["gamma4_phys_25"], gamma4_tau_phys_25=r["gamma4_tau_phys_25"],
            gamma4_phys_50=r["gamma4_phys_50"], gamma4_tau_phys_50=r["gamma4_tau_phys_50"],
            gamma4_alf_25="", gamma4_tau_alf_25="", gamma4_alf_50="", gamma4_tau_alf_50="",
            gammaN4_phys_25="", lin23_n4_even_tau="", lin23_n4_odd_tau="", lin23_n4_even_us="", lin23_n4_odd_us="",
        ))

    with (RES24 / "comparison.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    _plot_modes(v7_data)
    _plot_hill_vs_v7(rows, v7_data)
    _plot_slices(v7_data)

    # Audit local Exp 24 footprint against 30 MB budget
    total_bytes = sum(p.stat().st_size for p in EXP24.rglob("*") if p.is_file())
    if total_bytes > _LIMIT:
        raise ValueError(f"Exp 24 directory {total_bytes:,} exceeds {_LIMIT:,}")
    check_rss(1024)
    print(f"EXP24_REPORT_OK total_bytes={total_bytes:,} ({total_bytes/1024/1024:.2f} MB)")
    for r in rows:
        print(f"{r['case']:20s} retain={r['retain_pct']:.3f}% both10={r['both10']:2d}/64 "
              f"B_n4(25)={r['B_n4_25_pct']:.2f}% g4(25)={r['gamma4_phys_25']:.3f}/us "
              f"g4*tau={r['gamma4_tau_phys_25']:.3f} tilt={r['tilt_deg']:.3f}deg")


def _plot_modes(v7_data):
    fig, axes = plt.subplots(3, 3, figsize=(13.5, 10.5), layout="constrained", sharex=True)
    fig.suptitle("Exp 24 V7 Smooth-SOL (E=1.5, b=0.70): Magnetic Harmonic Perturbation (%)", fontsize=14)
    cols = {"n1": "#7f8c8d", "n2": "#16a085", "n3": "#2c3e50", "n4": "#d35400", "high": "#1a1a1a"}
    for i, (case, *_rest) in enumerate(V7_CASES):
        modes = v7_data[case]["modes"]
        for j, sig in enumerate((0, 25, 50)):
            ax = axes[i, j]
            pts = [r for r in modes if r["field"] == "B" and int(float(r["sigma"])) == sig and float(r["ns"]) > 0]
            ts = [float(r["ns"]) * 1e-3 for r in pts]
            for comp in ("n1", "n2", "n3", "n4", "high"):
                ys = [float(r[comp]) for r in pts]
                lbl = "n>=3 sum" if comp == "high" else f"n={comp[1]}"
                ax.plot(ts, ys, "o--" if comp == "high" else "o-", ms=4, color=cols[comp], label=lbl)
            ax.set_yscale("log")
            ax.set_xticks([1.6, 2.4, 3.2, 4.0])
            ax.grid(alpha=0.18, which="both")
            title_s = f"{sig} mm" if sig else "unsmoothed"
            ax.set_title(f"{case} | {title_s}", fontsize=11)
            if i == 2:
                ax.set_xlabel("Time (us)")
            if j == 0:
                ax.set_ylabel("Relative amplitude (%)")
    for j in range(3):
        lo = min(axes[i, j].get_ylim()[0] for i in range(3))
        hi = max(axes[i, j].get_ylim()[1] for i in range(3))
        for i in range(3):
            axes[i, j].set_ylim(lo, hi)
    axes[0, 0].legend(loc="lower right", fontsize=8, frameon=True)
    fig.savefig(FIG24 / "modes_compare.png", dpi=200)
    plt.close(fig)


def _plot_hill_vs_v7(rows, v7_data):
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6), layout="constrained")
    fig.suptitle("V7 Smooth-SOL (b=0.70) vs Historical Hill Benchmarks (E=1.5, t=4.0 us)", fontsize=14)
    labels = ["V7 P18\n(0.46m)", "V7 P15\n(0.52m)", "V7 F18\n(0.72m)",
              "Hill 18\n(0.46m)", "Hill 15\n(0.52m)", "Hill 19\n(Per.)"]
    colors = ["#1f77b4", "#2ca02c", "#17becf", "#d62728", "#ff7f0e", "#7f7f7f"]
    x = np.arange(len(rows))

    # (a) 4us flux loss (%)
    ax = axes[0, 0]
    loss = [100.0 - r["retain_pct"] for r in rows]
    ax.bar(x, loss, color=colors)
    ax.set_title("4.0 us Trapped Flux Loss (%) - Lower is Better")
    ax.set_ylabel("Flux loss (%)")
    ax.set_xticks(x, labels, fontsize=9)
    ax.grid(alpha=0.18, axis="y")
    for xi, yi in zip(x, loss):
        ax.text(xi, yi + 0.012, f"{yi:.3f}%", ha="center", va="bottom", fontsize=8)

    # (b) 4us bidirectional <=10mm returns
    ax = axes[0, 1]
    b10 = [r["both10"] for r in rows]
    ax.bar(x, b10, color=colors)
    ax.set_title("4.0 us Bidirectional Field-Line Return <=10 mm (of 64)")
    ax.set_ylabel("Returned seeds")
    ax.set_ylim(0, 68)
    ax.set_xticks(x, labels, fontsize=9)
    ax.grid(alpha=0.18, axis="y")
    for xi, yi in zip(x, b10):
        ax.text(xi, yi + 1.0, f"{yi}/64", ha="center", va="bottom", fontsize=8.5)

    # (c) 4us 25mm n=4 magnetic amplitude
    ax = axes[1, 0]
    amp = [r["B_n4_25_pct"] for r in rows]
    ax.bar(x, amp, color=colors)
    ax.set_title("4.0 us Magnetic n=4 Amplitude (25 mm Smoothed)")
    ax.set_ylabel("Relative amplitude (%)")
    ax.set_xticks(x, labels, fontsize=9)
    ax.grid(alpha=0.18, axis="y")
    for xi, yi in zip(x, amp):
        ax.text(xi, yi + 0.18, f"{yi:.2f}%", ha="center", va="bottom", fontsize=8.5)

    # (d) 2.4-4.0 us physical n=4 growth rate vs Exp 23 linear MHD even branch
    ax = axes[1, 1]
    g25 = [r["gamma4_phys_25"] for r in rows]
    g50 = [r["gamma4_phys_50"] for r in rows]
    ax.bar(x - 0.18, g25, width=0.35, color=colors, alpha=0.95, label="WarpX 25 mm")
    ax.bar(x + 0.18, g50, width=0.35, color=colors, alpha=0.45, hatch="//", label="WarpX 50 mm")
    for xi, r in enumerate(rows[:3]):
        ax.plot(xi, r["lin23_n4_even_us"], "D", color="black", ms=6,
                label="Exp 23 linear n=4 even" if xi == 0 else None)
    ax.set_title("n=4 Growth Rate (2.4-4.0 us, 1/us) vs Linear MHD")
    ax.set_ylabel("Growth rate gamma_4 (1/us)")
    ax.set_ylim(0, 1.18)
    ax.set_xticks(x, labels, fontsize=9)
    ax.grid(alpha=0.18, axis="y")
    ax.legend(loc="upper right", fontsize=8)

    fig.savefig(FIG24 / "hill_vs_v7.png", dpi=200)
    plt.close(fig)


def _plot_slices(v7_data):
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 11.5), layout="constrained")
    fig.suptitle("Exp 24 V7 Smooth-SOL (b=0.70): Midplane & Meridional Density at t = 4.0 us", fontsize=14)
    for i, (case, _cid, rw, *_rest) in enumerate(V7_CASES):
        sl = np.load(v7_data[case]["ld"] / "slices.npz")
        x, y, z = sl["x"], sl["y"], sl["z"]
        mid_n = sl["mid_n_8000"] * 1e-21
        mer_n = sl["mer_n_8000"] * 1e-21
        ax0, ax1 = axes[i]
        im0 = ax0.pcolormesh(x, y, mid_n.T, shading="auto", cmap="inferno", vmin=0.0, vmax=2.1)
        th = np.linspace(0, 2 * np.pi, 256)
        ax0.plot(rw * np.cos(th), rw * np.sin(th), "w--", lw=1.0, label="PEC wall")
        ax0.plot(0.40 * np.cos(th), 0.40 * np.sin(th), "c:", lw=1.0, label="t=0 Rs")
        ax0.set_aspect("equal")
        ax0.set_title(f"{case} (Rw={rw:.3f} m) Midplane z=0, n (10^21 m^-3)")
        ax0.set_xlabel("x (m)")
        ax0.set_ylabel("y (m)")
        fig.colorbar(im0, ax=ax0, fraction=0.046, pad=0.04)

        im1 = ax1.pcolormesh(z, x, mer_n, shading="auto", cmap="inferno", vmin=0.0, vmax=2.1)
        ax1.axhline(rw, color="w", ls="--", lw=1.0)
        ax1.axhline(-rw, color="w", ls="--", lw=1.0)
        ax1.set_aspect("equal")
        ax1.set_title(f"{case} Meridional y=0, n (10^21 m^-3)")
        ax1.set_xlabel("z (m)")
        ax1.set_ylabel("x (m)")
        fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.04)
    fig.savefig(FIG24 / "slices_4us.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    build_summary()

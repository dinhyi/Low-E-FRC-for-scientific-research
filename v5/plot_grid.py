"""Plot grid_report.py's comparisons, using the V4 figure style.

From the project root in the local warpx-env environment:
python v5/plot_grid.py --csv RUN/results/grid_comparison.csv --out comparison.png
"""
import argparse
import csv
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v1"))
from figures import GRID, MUTED, ORANGE, TEAL, Line2D, MaxNLocator, heading, plt


PANELS = (
    ("B4_pct", "a    磁场 n = 4 扰动幅度（%）"),
    ("B50_pct", "b    磁场整体变化幅度（%）"),
    ("flux_change_pct", "c    中平面反向磁通的相对变化（%）"),
    ("elongation", "d    拉长比"),
)
BACKGROUND = (
    ("B1_pct", "a    磁场 n = 1 扰动幅度（%）"),
    ("B2_pct", "b    磁场 n = 2 扰动幅度（%）"),
    ("B_raw_pct", "c    未平滑的磁场变化幅度（%）"),
    ("N_raw_pct", "d    未平滑的离子密度变化幅度（%）"),
)
STANDARD_NS = [0, 1400, 1600]
SHORT_NS = list(range(0, 121, 20))
LONG_NS = SHORT_NS + list(range(200, 1601, 200))


def read_comparison(path, panels=PANELS):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    time_ns = [float(row["time_ns"]) for row in rows]
    if time_ns not in (SHORT_NS, LONG_NS, STANDARD_NS):
        raise ValueError("Expected 3, 7 or 15 complete snapshots in chronological order")
    data = {}
    for key, _ in panels:
        for field in (key, "v4_" + key):
            values = [float(row[field]) for row in rows]
            if not all(map(math.isfinite, values)):
                raise ValueError(f"Non-finite values in {field}")
            data[field] = values
    return time_ns, data


def plot(path, output, background=False):
    panels = BACKGROUND if background else PANELS
    time_ns, data = read_comparison(path, panels)
    sparse = time_ns == STANDARD_NS
    long_run = time_ns != SHORT_NS
    dt_label = "V5 主步长 0.5 ns，V4 主步长 1 ns" if sparse else "主步长 1 ns"
    unit = "µs" if long_run else "ns"
    time = [t / 1000 for t in time_ns] if long_run else time_ns
    ticks = [i / 5 for i in range(9)] if long_run else time
    size = 3.4 if long_run else 5.6
    if sparse:
        ticks, size = time, 7
    fig, axes = plt.subplots(2, 2, figsize=(14.4, 9.6))
    title = "无外加扰动时的磁场和密度变化" if background else "网格加密前后的磁场变化与拉长比"
    heading(fig, f"静态 FRC    /    Hill 平衡      0–{time[-1]:g} {unit}",
            title,
            f"分离面初始半径 0.40 m    ·    每格 64 个宏粒子    ·    {dt_label}    ·    {len(time)} 个采样时刻")
    fig.subplots_adjust(left=.091, right=.956, top=.710, bottom=.155,
                        wspace=.27, hspace=.57)
    for ax, (key, title) in zip(axes.flat, panels):
        ax.set_title(title, loc="left", pad=12)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=.8)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=3))
        ax.ticklabel_format(style="plain", axis="y", useOffset=False)
        ax.set(xticks=ticks, xlim=(-time[-1]*.015, time[-1]*1.015))
        ax.margins(y=.12)
        if key in ("flux_change_pct", "elongation"):
            ax.axhline(0 if key == "flux_change_pct" else 1, color=MUTED, lw=.85, ls=":")
        ax.plot(time, data[key], "s" if sparse else "-s", color=TEAL, lw=2.1, ms=size*.77,
                label="V5     160³    ·    每步 8 个磁场子步")
        ax.plot(time, data["v4_" + key], "o" if sparse else "--o", color=ORANGE, lw=1.8, ms=size,
                markerfacecolor="none", markeredgewidth=1.15,
                label="V4     112³    ·    每步 4 个磁场子步")
    for ax in axes[1]:
        ax.set_xlabel(f"时间（{unit}）")
    lines, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(lines[::-1], labels[::-1], loc="upper right", bbox_to_anchor=(.964, .936),
               fontsize=12, handlelength=3.2, labelspacing=.75, markerscale=1.3)
    fig.add_artist(Line2D([.052, .962], [.079, .079], color=GRID, lw=1,
                          transform=fig.transFigure))
    note = ("上下两排均在半径 0.40 m 球内统计，相对各自初态计算。上排用标准差 50 mm 的高斯平滑，"
            "方位分量还不能单独确定倾斜或旋转。"
            if background else
            "上排用标准差 50 mm 的高斯平滑，在半径 0.40 m 球内统计。"
            "下排使用未平滑的磁场。变化量以各自初态为准，连线仅供读图。")
    if sparse:
        note = note.replace("，连线仅供读图", "") + "  仅展示实测的三个时刻。"
    fig.text(.052, .032, note, color=MUTED, fontsize=11.8)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--background", action="store_true", help="Show n=1, n=2 and unfiltered changes")
    args = parser.parse_args()
    if args.out.suffix.lower() != ".png":
        parser.error("--out must end in .png")
    plot(args.csv, args.out, background=args.background)

"""Compare per-step maxima and the locations measured on the saved V5 fields."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "v1"))
from figures import GRID, INK, MUTED, ORANGE, TEAL, Line2D, heading, plt
from hill import Hill


def plot():
    source = HERE / "results/hill160_1600"
    v4 = np.loadtxt(source / "v4_maxima.csv", skiprows=1, delimiter=",")
    v5 = np.loadtxt(source / "extrema.txt")
    points = np.genfromtxt(source / "peaks.csv", delimiter=",", names=True)
    for rows in (v4, v5):
        np.testing.assert_array_equal(rows[:, 0], np.arange(1601))
    steps = points["time_ns"].astype(int)
    np.testing.assert_allclose(points["E_max"], v5[steps, 5], rtol=1.e-12)
    np.testing.assert_allclose(points["B_max"], v5[steps, 9], rtol=1.e-12)
    first = np.flatnonzero(v5[:, 5] > 5.e5)[0]
    model = Hill()
    fig, (left, right) = plt.subplots(1, 2, figsize=(14.4, 7.5))
    heading(fig, "静态 FRC    /    Hill 平衡      0–1.60 µs",
            "局部电场在后期增强，峰值出现在外围",
            "左图每 1 ns 记录一次全域最大值    ·    右图只标出实际读取三维场的五个时刻")
    fig.subplots_adjust(left=.09, right=.957, top=.684, bottom=.214, wspace=.245)
    left.set_title("a    全域最大电场（MV/m）", loc="left", pad=14)
    left.plot(v5[:, 0]/1000, v5[:, 5]/1.e6, color=TEAL, lw=1.35, label="V5    160³")
    left.plot(v4[:, 0]/1000, v4[:, 1]/1.e6, color=ORANGE, lw=1.3, label="V4    112³")
    left.set_ylim(0, 2.03)
    left.axvline(first/1000, ls=":", lw=1, color=MUTED)
    left.text(first/1000-.045, .76, f"{first/1000:.3f} µs\n首次超过 0.5 MV/m",
              ha="right", color=INK, fontsize=11)
    left.legend(loc="upper left", fontsize=11)
    right.set_title("b    V5 电场最大处到中心的距离（m）", loc="left", pad=14)
    right.set_ylim(0, .82)
    right.axhspan(model.screen_start, model.screen_end, color="#e8dcca", alpha=.75)
    right.text(.04, .61, "外围磁场过渡区\n0.52–0.76 m", color=INK, fontsize=11)
    right.axhline(model.radius, lw=1.1, color=MUTED, ls="--")
    right.text(.04, .32, "初始分离面半径  0.40 m", color=MUTED, fontsize=11)
    right.scatter(steps/1000, points["E_distance_m"], s=53, color=TEAL, zorder=3)
    for ax in (left, right):
        ax.set_axisbelow(True)
        ax.grid(axis="y", lw=.8, color=GRID)
        ax.set(xticks=np.arange(9)*.2, xlim=(-.04, 1.64), xlabel="时间（µs）")
    fig.add_artist(Line2D([.052, .962], [.107, .107], color=GRID, lw=1,
                          transform=fig.transFigure))
    count = int(points["E_over_500k_Vm_cells"][-1])
    assert steps[-1] == 1600 and count == points["E_over_500k_screen"][-1]
    fig.text(.052, .05, f"1.60 µs 时，电场超过 0.5 MV/m 的 {count:,} 个网格单元都在外围磁场过渡区。"
             "峰值所在的位置还不能说明电场增强的原因。", fontsize=11.5, color=MUTED)
    (HERE / "fig").mkdir(exist_ok=True)
    fig.savefig(HERE / "fig/field_peaks.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot()

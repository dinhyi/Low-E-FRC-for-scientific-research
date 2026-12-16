"""Replot from small diagnostics only. No solver or 3D field files needed."""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "v1"))
from figures import GRID, MUTED, ORANGE, TEAL, Line2D, heading, plt
from hill import Q

parent = HERE.parent/"results/hill160_1600"
run = HERE/"run_1438969"
fig,axes = plt.subplots(2,2,figsize=(14.4,9.6))
heading(fig, "V5    /    静态 FRC      0–1.60 µs", "缩短时间步前后的电磁场极值与质子动能",
        "160³    ·    同一初态    ·    每个主步 8 个磁场子步    ·    零电阻率    ·    无滤波")
fig.subplots_adjust(left=.087, right=.955, top=.710, bottom=.156, wspace=.26, hspace=.54)
labels = ["a    全域最大电场（MV/m）", "b    全域最大磁场（T）",
          r"c    全域最小离子密度（$10^{20}\,\mathrm{m}^{-3}$）", "d    全域质子动能相对初态的变化（%）"]
for ax, name in zip(axes.flat, labels):
    ax.set_title(name,loc='left',pad=12)
    ax.set_axisbelow(True)
    ax.grid(axis="y",color=GRID,lw=.8)
    ax.set(xlim=(-.025,1.625),xticks=np.linspace(0,1.6,9))
for ax in axes[1]:
    ax.set_xlabel("时间（µs）")
for folder, color, label in [(parent,ORANGE,"原作业    1.0 ns"),(run,TEAL,"方案 A    0.5 ns")]:
    e = np.loadtxt(folder/"extrema.txt")
    k = np.loadtxt(folder/"energy.txt")
    axes[0,0].plot(e[:,1]*1.e6,e[:,5]/1.e6,c=color,lw=1.15,label=label)
    axes[0,1].plot(e[:,1]*1.e6,e[:,9],c=color,lw=1.15)
    axes[1,1].plot(k[:,1]*1.e6,100*(k[:,2]/k[0,2]-1),c=color,lw=1.9)
r = np.loadtxt(run/"rho_bounds.txt")
ref = np.genfromtxt(parent/"peaks.csv",delimiter=",",names=True)
axes[1,0].plot(r[:,1]*1.e6,r[:,3]/(Q*1.e20),c=TEAL,lw=1.65)
axes[1,0].scatter(ref["time_ns"]/1000,ref["min_ni_m3"]/1.e20,
                  facecolors="none",edgecolors=ORANGE,s=45,lw=1.7,zorder=3)
axes[1,0].axhline(1,ls="--",lw=1,c=MUTED)
axes[1,0].set_ylim(0,2.15)
for ax in axes[0]:
    ax.axvline(1.252,ls=":",color=MUTED,lw=1)
lines,names = axes[0,0].get_legend_handles_labels()
fig.legend(lines,names,loc="upper right",bbox_to_anchor=(.965,.941),fontsize=12,handlelength=3.2)
fig.add_artist(Line2D([.052,.962],[.078,.078],lw=1,color=GRID,transform=fig.transFigure))
fig.text(.052,.033,"竖虚线标出原作业电场首次超过 0.5 MV/m 的时刻。密度图中，原作业只标出五帧，方案 A 每 10 ns 采样，横虚线为场求解的密度下限。",color=MUTED,fontsize=11.1)
fig.savefig(HERE/"comparison.png",dpi=140)
plt.close(fig)

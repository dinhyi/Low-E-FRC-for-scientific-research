"""Recreate publication figures from local small tables, without remote access."""
from pathlib import Path
import csv
import sys
import numpy as np
EXP=Path(__file__).resolve().parents[1]
ROOT=EXP.parents[1]
sys.path.insert(0,str(ROOT/"v1"))
from figures import plt, TEAL, BLUE, MUTED, INK, GRID, ORANGE, PAPER, heading, MaxNLocator
from hill import Q

OUT=EXP/"fig"
DATA=EXP/"results"
OLD=ROOT/"v5/results/hill160_1600_dt05"


def table(name,path=DATA):
    with (path/name).open(encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    return {key:np.array([float(r[key]) if r[key] else np.nan for r in rows])
            for key in rows[0]}


def start(no,title,caption):
    fig,axes=plt.subplots(2,2,figsize=(14.4,9.6))
    heading(fig,"静态 FRC    /    实验 01     ·     V5     /     "+no+"     ·     1447582",title,caption)
    fig.subplots_adjust(left=.085,right=.95,top=.704,bottom=.154,wspace=.27,hspace=.58)
    return fig,axes.ravel()


def finish(fig,axes,name,note):
    for i,ax in enumerate(axes):
        ax.set_axisbelow(True)
        ax.grid(axis="y",color=GRID,lw=.8)
        ax.set(xticks=np.arange(0,4.01,.8),xlim=(-.07,4.07))
        ax.ticklabel_format(axis="y",style="plain",useOffset=False)
        if i>=2:
            ax.set_xlabel("时间（µs）")
        if len(ax.get_legend_handles_labels()[0])>0:
            ax.legend(loc="best",fontsize=10,ncols=2,handlelength=1.6,
                      frameon=True,facecolor=PAPER,framealpha=.88,edgecolor="none")
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=3))
    fig.text(.052,.033,note,fontsize=11,color=MUTED)
    fig.savefig(OUT/name,dpi=150)
    plt.close(fig)


def panel(ax,title):
    ax.set_title(title,loc="left",pad=11)
    ax.margins(y=.14)


def series(ax,t,y,label=None,color=TEAL,marker="o"):
    ax.plot(t,y,marker=marker,color=color,lw=1.9,ms=5.4,label=label)


def reference(ax,old,key):
    ax.scatter(old["time_ns"]/1000,old[key],s=94,facecolor="none",lw=1.35,
               edgecolors=ORANGE,label="原 V5 基准",zorder=4)


def main():
    OUT.mkdir(exist_ok=True)
    g=table("grid.csv")
    s=table("shell.csv")
    c=table("returns.csv")
    old=table("grid.csv",OLD)
    t=g["time_ns"]/1000
    k=table("energy.csv")
    d=table("rho_bounds.csv")
    x=np.vstack([np.loadtxt(DATA/f"extrema_{i}.csv",delimiter=",",skiprows=1) for i in (0,4001)])
    fig,a=start("01","无扰动平衡的磁通、形状和方位分量",
        "Hill 160³    ·    主步长 0.5 ns    ·    每步 8 个磁场子步    ·    空心圆标出作业 1438969 的三个共同采样点")
    panel(a[0],"a    反向磁通相对初态的变化（%）")
    series(a[0],t,g["flux_change_pct"],"本次实验")
    reference(a[0],old,"flux_change_pct")
    panel(a[1],"b    拉长比")
    series(a[1],t,g["elongation"],"本次实验")
    reference(a[1],old,"elongation")
    for axis,key,title in [(a[2],"B","c    磁场扰动幅度（%）"),(a[3],"N","d    离子密度扰动幅度（%）")]:
        panel(axis,title)
        for n,color,marker in [(1,BLUE,"o"),(2,ORANGE,"s"),(4,TEAL,"D"),(50,INK,"^")]:
            series(axis,t,g[f"{key}{n}_pct"],"总变化" if n==50 else f"n = {n}",color,marker)
    finish(fig,a,"equilibrium.png","上排使用原始场。下排在半径 0.40 m 球内统计，高斯平滑标准差为 5 cm，各量均以本组初态为准。七帧之间的连线仅供读图。")
    fig,a=start("02","全域极值和外围短波演化",
        "电场、磁场每步记录    ·    密度每 10 ns 记录    ·    右下图取赤道环带内相对初始场的横向磁扰动")
    panel(a[0],"a    全域最大电场（MV/m）")
    a[0].plot(x[:,1]*1e6,x[:,5]/1e6,c=TEAL,lw=1.2)
    if x[:,5].max()>3.e5:
        a[0].axhline(.5,color=ORANGE,ls="--",label="观察线 0.5")
    panel(a[1],"b    全域最大磁场（T）")
    a[1].plot(x[:,1]*1e6,x[:,9],c=BLUE,lw=1.1)
    panel(a[2],r"c    最低离子密度（$10^{20}\ \mathrm{m}^{-3}$）")
    a[2].plot(d["time_s"]*1e6,d["rho_min"]/Q*1e-20,c=TEAL,lw=1.35)
    a[2].axhline(1,color=ORANGE,ls="--",label="求解器密度下限")
    panel(a[3],"d    横向磁场均方根（mT）")
    series(a[3],t,s["B_rms"]*1e3,"全频带",BLUE)
    series(a[3],t,s["B_short_rms"]*1e3,"波长 ≤ 4 格",ORANGE,"s")
    finish(fig,a,"shell.png","短波谱取圆柱半径 0.60–0.64 m、|z| < 0.24 m 的 1588 条轴向采样线。每条线长 48 格，减去加权均值，使用 Hann 窗。")
    fig,a=start("03","磁力线绕行一圈后，返回位置有多接近起点？",
        "未平滑三维磁场    ·    4 个初始磁通层 × 16 个方位    ·    每个起点沿磁场正反两向积分    ·    网格间距 10 mm")
    panel(a[0],"a    两个方向都满足条件的起点比例（%）")
    for key,label,color,marker in [("both_crossed","再次穿过内侧截面",BLUE,"^"),
                                   ("both_20mm","偏移 ≤ 20 mm",ORANGE,"s"),("both_10mm","偏移 ≤ 10 mm",TEAL,"o")]:
        series(a[0],t,100*c[key]/64,label,color,marker)
    a[0].set_ylim(-4,108)
    panel(a[1],"b    两个方向中较大的返回偏移（mm）")
    series(a[1],t,c["median_mm"],"中位数",TEAL)
    series(a[1],t,c["p90_mm"],"90 分位",ORANGE,"s")
    a[1].axhline(10,c=MUTED,ls=":",lw=1)
    panel(a[2],"c    正反方向各自的 10 mm 内返回率（%）")
    series(a[2],t,c["forward_10mm"]*100/64,"正向",TEAL)
    series(a[2],t,c["reverse_10mm"]*100/64,"反向",BLUE,"s")
    a[2].set_ylim(-4,108)
    panel(a[3],"d    各初始磁通层的双向 10 mm 内返回数")
    lines=np.genfromtxt(DATA/"lines.csv",delimiter=",",names=True,dtype=None,encoding="utf8")
    for lev,color,m in zip([.2,.4,.6,.8],[TEAL,BLUE,ORANGE,INK],["s","o","^","D"]):
        nums=[]
        for time in g["time_ns"]:
            row=lines[(lines["time_ns"]==time)&(lines["flux_level"]==lev)]
            assert len(row)==32
            nums.append(sum(np.all(row["distance_mm"][row["azimuth_deg"]==angle]<=10)
                            for angle in np.unique(row["azimuth_deg"])))
        series(a[3],t,nums,f"{lev:.0%}",color,m)
    a[3].set_ylim(-.6,17)
    finish(fig,a,"returns.png","未返回的起点计入总数 64，不计入偏移分位数。右下图每层 16 个起点。单圈返回检查无法单独证明三维磁面闭合。")
    fig,a=start("04","低阶形变与粒子动能",
        "倾角、椭圆度来自扣除背景后重新定心的密度二阶矩    ·    质子动能每 20 ns 记录")
    panel(a[0],"a    密度主轴倾角（°）")
    series(a[0],t,g["tilt_deg"])
    panel(a[1],"b    密度截面椭圆度（%）")
    series(a[1],t,g["ellipse_pct"],color=BLUE)
    panel(a[2],"c    全域质子动能相对初态的变化（%）")
    a[2].plot(k["time_s"]*1e6,100*(k["proton_J"]/k["proton_J"][0]-1),color=ORANGE,lw=1.9)
    panel(a[3],"d    未平滑的场变化幅度（%）")
    series(a[3],t,g["B_raw_pct"],"磁场")
    series(a[3],t,g["N_raw_pct"],"离子密度",BLUE,"s")
    finish(fig,a,"background.png","主轴倾角和椭圆度反映整体形变，无法单独判定模增长或旋转。周期域中的质子动能变化不等于总能量误差。")


if __name__=="__main__":
    main()

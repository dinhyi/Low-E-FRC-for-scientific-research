"""Reconstruct the comparison figures from archived analysis tables."""
import argparse
import numpy as np

from cases4 import HERE, OUT
from compare4 import rows, series
from figures import plt, heading, INK, MUTED, TEAL, BLUE, ORANGE, GRID, PAPER, Line2D

FIG = HERE/"fig"
PROFILES = [("hill","Hill 基准",ORANGE),("smooth","平滑平衡",TEAL)]


def frame(section,title,subtitle):
    fig,axes = plt.subplots(2,2,figsize=(14.2,9.2))
    heading(fig,"静态 FRC    /    第四轮     "+section,title,subtitle)
    fig.subplots_adjust(left=.087,right=.952,top=.712,bottom=.122,hspace=.66,wspace=.23)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y",lw=.7,color=GRID)
    return fig,axes.ravel()


def save(fig,path,note):
    FIG.mkdir(exist_ok=True)
    fig.text(.053,.022,note,fontsize=11.3,color=MUTED)
    fig.savefig(FIG/(path+".png"),dpi=160)
    plt.close(fig)


def initial():
    fig,a = frame("01     起步检查","初始电场会产生每圈四次起伏的磁场变化",
        "按法拉第定律对磁场子步的电场求旋度。两套 64³ 短时计算检验第 1 ns 的预测，96³ 长算例检验这一分布能保留多久。")
    induction = rows(OUT/"induction.csv")
    early = rows(OUT/"first_steps.csv")
    pairs = rows(OUT/"pairs.csv")
    tests = ("default","short","seed53","paired","jitter")
    for profile,label,color in PROFILES:
        sel = [r for r in induction if r["tag"]=="z" and r["profile"]==profile]
        a[0].plot(series(sel,"cells"),series(sel,"dB4_pct_us"),"o-",color=color,label=label,lw=2)
        probe = {r["case"]:r for r in early if float(r["ns"])==1.}
        values = [probe[profile+"_"+k] for k in tests]
        a[1].plot(np.arange(5),series(values,"cosine"),"o-",label=label,color=color,lw=1.8)
        c = [r for r in pairs if r["case"]==profile+"96_1600"]
        t = series(c,"time_ns")/1000
        a[2].plot(t,series(c,"initial_derivative_cosine"),label=label,color=color,lw=2)
        series0 = rows(OUT/(profile+"96_1600")/"history.csv")
        a[3].plot(series(series0,"time_ns")/1000,series(series0,"B4_pct"),label=label,color=color,lw=2.1)
        rate = float(next(r["dB4_pct_us"] for r in sel if r["cells"]=="96"))
        a[3].plot(t,t*rate,"--",color=color,lw=1.5)
    a[0].set(ylim=(0,.25),xticks=[64,80,96,112],xlabel="每轴网格数")
    a[1].set(ylim=(.9988,1.0001),xticks=np.arange(5),xticklabels=["参照","半步长","换种子","原始速度对","改变位置"],
             xlabel="每项仅调整一个因素")
    a[1].ticklabel_format(style="plain",axis="y",useOffset=False)
    a[2].set(xlim=(0,1.6),ylim=(-.17,1.02),xlabel="时间（µs）")
    a[2].axhline(0,color=MUTED,linewidth=.8)
    a[3].set(ylim=(0,4),xlim=(0,1.6),xlabel="时间（µs）")
    for i,title in enumerate(["初始 n = 4 磁场变化率（% / µs）","1 ns 时实测与预测的空间相似度",
                              "96³ 计算与初始变化方向的空间相似度","96³ 实测幅度（%）与初始速率的线性外推"]):
        a[i].set_title(title,loc="left",pad=11)
        a[i].legend(loc="upper right" if i<3 else "upper left",ncol=2)
    save(fig,"induction","相似度为两组三维复数分量归一化内积的实部，保留相位。右下虚线只表示假定变化率不变的结果，实际磁场在继续调整。")


def refine():
    from matplotlib.ticker import FixedLocator,FuncFormatter,NullFormatter
    data = rows(OUT/"refine_induction.csv")
    fig,axes = plt.subplots(1,2,figsize=(14.2,6.75))
    heading(fig,"静态 FRC    /    第四轮     初始网格加密","格距越小，初始磁场的四次起伏增长得越慢",
        "初始磁场变化率由加载时的离散磁力和密度直接计算。所有点均为静态计算，未做 512³ 粒子时间推进。")
    fig.subplots_adjust(left=.079,right=.96,top=.68,bottom=.19,wspace=.22)
    for ax,sigma in zip(axes,[50,25]):
        for p,label,color in PROFILES:
            sel = [r for r in data if r["profile"]==p and int(r["nz"])==96 and float(r["sigma_mm"])==sigma]
            x,y = series(sel,"dx_mm"),series(sel,"n4_pct_per_us")
            ax.loglog(x,y,marker="o",label=label,color=color,lw=2.1,ms=5)
        ax.set_title(f"诊断平滑宽度 {sigma/10:g} cm · 初始变化率（% / µs）",loc="left",pad=13)
        ax.axvline(1600/112,color=MUTED,lw=1,ls="--")
        ax.set_xlim(27.5,2.85)
        ax.set_xlabel("格距（mm）")
        ax.xaxis.set_major_locator(FixedLocator([25,20,14.286,10,7.143,5,3.125]))
        ax.yaxis.set_major_locator(FixedLocator([.005,.01,.02,.05,.1,.2,.5,1]))
        for axis in (ax.xaxis,ax.yaxis):
            axis.set_major_formatter(FuncFormatter(lambda a,_: f"{a:g}"))
            axis.set_minor_formatter(NullFormatter())
        ax.set_ylim(.004,1.)
        ax.grid(axis="y",color=GRID,lw=.8)
        ax.legend(loc="upper right")
    save(fig,"refinement","横、纵轴均为对数刻度。虚线标出 112³ 对应的格距。右侧更密的网格用于研究起步时的离散误差，不能推知 1.6 µs 的结果。")


def grid():
    fig,a = frame("02     网格加密","改变格距后，磁场的四次起伏如何演化？",
           "两组各自固定物理尺寸、每格 64 个宏粒子、主步长 1 ns 和四个磁子步。下排检查另一种平滑宽度和密度变化。")
    colors = ["#9e3a22","#ca821c",TEAL,BLUE]
    scores = rows(OUT/"comparison.csv")
    for index,(p,label,color) in enumerate(PROFILES):
        by_grid = sorted([r for r in scores if r["profile"]==p and r["factor"] in ("grid","v3")],
                         key=lambda r:float(r["grid"]))
        for r in by_grid:
            data = rows(OUT/r["case"]/"history.csv")
            n = int(r["grid"])
            a[index].plot(series(data,"time_ns")*.001,series(data,"B4_pct"),
                          lw=2,color=colors[[64,80,96,112].index(n)],label=f"{n}³")
        a[index].set_title(label+" · n = 4 磁场变化幅度（%）",loc="left",pad=10)
        a[index].set(xlim=(0,1.6),ylim=(0,None),xlabel="时间（µs）")
        a[index].legend(ncol=2,loc="upper left")
        for k,ls in (("B4_end_pct","-"),("B4_end25_pct","--")):
            a[2].plot(series(by_grid,"grid"),series(by_grid,k),marker="o",color=color,ls=ls,lw=2,
                      label=label+("   5 cm" if ls=="-" else "   2.5 cm"))
        a[3].plot(series(by_grid,"grid"),series(by_grid,"N4_pct"),"o-",color=color,lw=2,label=label)
    ymax = max(ax.get_ylim()[1] for ax in a[:2])
    for ax in a[:2]:
        ax.set_ylim(0,1.05*ymax)
    for i,title in enumerate(["末帧 n = 4 磁场变化 · 两种平滑宽度（%）","末帧 n = 4 密度变化 · 5 cm 平滑（%）"],2):
        a[i].set_title(title,loc="left",pad=10)
        a[i].set(ylim=(0,a[i].get_ylim()[1]*1.28),xticks=[64,80,96,112],xlabel="每轴网格数")
        a[i].legend(loc="upper right",ncol=2)
    save(fig,"grid","幅度按各自的初始场归一化。网格加密保持每格粒子数不变，总粒子数随之增加。不同平滑宽度只用于诊断，不改变求解。")


def direction(n):
    fig,a = frame("03     改变网格方向","转动整套平衡，检查每圈起伏次数是否改变",
             f"两列使用同一套平滑平衡和同一组随机数，均为 {n}³。左列沿网格轴，右列沿立方体体对角线，外场随平衡一起转动。")
    titles = ["沿网格轴","沿体对角线"]
    for i,tail in enumerate(("","_body")):
        name = f"smooth{n}"+tail if n!=96 or tail else "smooth96_1600"
        data = rows(OUT/name/"history.csv")
        time = series(data,"time_ns")*.001
        for m,color in [(3,BLUE),(4,ORANGE),(5,MUTED)]:
            a[i].plot(time,series(data,f"B{m}_pct"),color=color,lw=2,label=f"n = {m}")
        a[i].set_title(titles[i]+" · 磁场变化幅度（%）",loc="left",pad=11)
        a[i].set(xlim=(0,1.6),xlabel="时间（µs）")
        a[i].legend(ncol=3,loc="upper left")
        modes = np.arange(1,10)
        values = [float(data[-1][f"B{k}_pct"]) for k in modes]
        bars = a[2+i].bar(modes,values,width=.64,color=[{3:BLUE,4:ORANGE}.get(k,"#8dabb0") for k in modes])
        a[2+i].bar_label(bars,padding=4,fmt="%.2f",color=MUTED,fontsize=9.3)
        a[2+i].set_title(titles[i]+" · 1.60 µs 时各分量的幅度（%）",loc="left",pad=11)
        a[2+i].set(xticks=modes,xlabel="方位模数 n")
    upper = 1.13*max(ax.get_ylim()[1] for ax in a)
    for ax in a:
        ax.set_ylim(0,upper)
    save(fig,f"direction{n}","每组在自身的物理轴周围分解三个磁场分量。此处同时改变了物理轴相对网格和周期边界的方向。边界距离的影响见 25 mm 格距下的独立对照。")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--figures",nargs="+",default=["initial"])
    args=cli.parse_args()
    for key in args.figures:
        if key.startswith("direction"):
            direction(int(key[9:]))
        else:
            {"initial":initial,"grid":grid,"refine":refine}[key]()

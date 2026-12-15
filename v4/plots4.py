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
        "按法拉第定律对实际加载的电场求旋度。两组 64³ 短时计算检验第 1 ns 的预测，96³ 长算例检验这一分布能保留多久。")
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
    a[1].set(ylim=(.998,.9999),xticks=np.arange(5),xticklabels=["参照","半步长","换种子","原始速度对","改变位置"],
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


if __name__=="__main__":
    initial()

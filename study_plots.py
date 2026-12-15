"""Plot physical and numerical observables separately from saved CSV results."""
import csv
import numpy as np
from figures import plt,heading,TEAL,BLUE,INK,ORANGE,MUTED,GRID
from study_analysis import OUT,ROOT

DIR=ROOT/"study"/"fig"
DIR.mkdir(exist_ok=True)
VIOLET="#7d5591"


def read(name):
    return np.genfromtxt(OUT/(name+".csv"),names=True,delimiter=",",encoding="utf8",dtype=None)


def panels(fig,labels):
    result=[]
    for i,(title,unit) in enumerate(labels):
        ax=fig.add_axes([.075+.477*(i%2),.51-.326*(i//2),.395,.196])
        ax.grid(axis="y",color=GRID,lw=.8)
        ax.set_title(title,loc="left",pad=12,fontsize=13)
        ax.set_xlabel(unit,labelpad=3)
        ax.tick_params(axis="both",labelsize=10)
        result.append(ax)
    return result


def line(ax,x,y,col,label,style="-"):
    ax.plot(x,y,marker="o",lw=2,ms=5,c=col,ls=style,label=label)


def convergence():
    fig=plt.figure(figsize=(13.6,8.15))
    heading(fig,"FRC    /    01      初态与收敛性","静态平衡得到改善，局部磁场仍受采样影响",
            "上排比较初始力平衡。下排比较 120 ns 时初始球内磁场相对起始时刻的变化。")
    axes=panels(fig,[("全域力平衡相对误差  (%)","每轴网格数"),("分离面内外各 5 cm 的相对误差  (%)","每轴网格数"),
                     ("加密网格  /  每格 16 个宏粒子","每轴网格数"),
                     ("增加每格宏粒子数  /  48³ 网格","每格宏粒子数")])
    for prefix,color,label in [("scan",ORANGE,"原剖面"),("poisson",TEAL,"校正后")]:
        with (ROOT/"study"/"balance"/(prefix+"_8ppc.csv")).open() as f:
            data=list(csv.DictReader(f))
        for ax,region in zip(axes,["box","layer_fixed"]):
            select=[r for r in data if r["region"]==region and int(r["cells"])<=96]
            line(ax,[int(r["cells"]) for r in select],[100*float(r["rel_force_local"]) for r in select],color,label)
            ax.set_xticks([40,48,64,80,96])
            ax.set_ylim(bottom=0)
            ax.legend(loc="upper right",ncol=2)
    data=read("baseline")
    for i,keys in enumerate([["correct40","correct48","correct64","correct80"],["correct48","double48","quad48"]]):
        ax=axes[i+2]
        vals=[data[data["case"]==name][0] for name in keys if name in data["case"]]
        x=[r[["grid","ppc"][i]] for r in vals]
        line(ax,x,[r["B_RMS_pct"] for r in vals],BLUE,"原始场  (%)")
        line(ax,x,[r["B_smoothed_RMS_pct"] for r in vals],TEAL,"平滑后  (%)")
        ax.set_xticks(x)
        ax.set_ylim(0,12)
        ax.legend(loc="upper left",ncol=2)
    fig.text(.061,.065,"平滑仅用于比较相同物理尺度。对各分量作标准差 5 cm 的三维高斯平滑后，重新计算相对均方根变化。",color=MUTED,fontsize=11)
    fig.text(.061,.028,"所有 40³ 至 80³ 演化均采用相同的外围电流与压力校正。96³ 仅做初态离散计算。",color=MUTED,fontsize=11)
    fig.savefig(DIR/"balance.png",dpi=155)
    plt.close(fig)


def modes(tag):
    num=1 if tag=="tilt" else 2
    main=read(tag)
    fig=plt.figure(figsize=(13.6,8.15))
    title="倾斜扰动的幅度与方位如何变化？" if num==1 else "椭圆形变的强弱和长轴方向需要分开看"
    heading(fig,"FRC    /    0"+str(num+1)+"      n = "+str(num)+("   倾斜" if num==1 else "   椭圆形变与旋转"),title,
            "主试验采用 40³ 网格，初始磁场保持不变。每 20 ns 取样，按正负扰动复振幅差的一半提取响应。")
    axes=panels(fig,[("密度分布的形变幅度  (%)","时间  (µs)"),
                     ("倾斜方位角相对初始值的变化  (°)" if num==1 else "椭圆长轴相对初始方向的变化  (°)","时间  (µs)"),
                     ("前 0.6 µs 的幅度对照  /  初始值为 1","时间  (µs)"),
                     ("内部轴向磁场的同阶分量  (mT)","时间  (µs)")])
    t=main["time_ns"]/1000
    for i in (0,1,3):
        axes[i].set_xlim(0,1.6)
        axes[i].set_xticks([0,.4,.8,1.2,1.6])
    other=read(tag+"_s53") if (OUT/(tag+"_s53.csv")).exists() else None
    for idx,signal,background,factor in [(0,"D_abs","unforced_abs",100),(3,"magnetic_abs_mT","magnetic_free_abs_mT",1)]:
        ax=axes[idx]
        ax.plot(t,main[signal]*factor,color=TEAL,lw=2.3,label="样本 A")
        if other is not None:
            ax.plot(t,other[signal]*factor,color=VIOLET,lw=1.7,label="样本 B")
        ax.plot(t,main[background]*factor,color=ORANGE,lw=1.6,ls="--",label="A 无扰动")
        ax.set_ylim(0,ax.get_ylim()[1]*1.27)
        ax.legend(loc="upper left",ncol=3,fontsize=9)
    axes[1].axhline(0,c=MUTED,lw=.8)
    axes[1].plot(t,main["raw_axis_shift_deg"],lw=2.2,c=TEAL)
    if other is not None:
        axes[1].plot(t,other["raw_axis_shift_deg"],lw=1.7,c=VIOLET)
    for suffix,color,label,ls in [("",TEAL,"主试验","-"),("_half",MUTED,"半幅",":"),
                                   ("_fine",ORANGE,"48³","--"),("_s31",VIOLET,"另一次采样","-.")]:
        if not (OUT/(tag+suffix+".csv")).exists():
            continue
        r=read(tag+suffix)
        axes[2].plot(r["time_ns"]*.001,r["amplitude_ratio"],c=color,label=label,ls=ls,lw=2)
    axes[2].set_xlim(0,.6)
    axes[2].legend(fontsize=9,ncol=2,loc="upper right")
    axes[2].set_ylim(.48,1.28)
    fig.text(.061,.066,"左上为密度矩的幅度，右上为从复相位得到的方向角。A 与 B 仅改变初始热速度抽样，左下另用第三组样本复核。",color=MUTED,fontsize=11)
    fig.text(.061,.028,"右下将轴向磁场投影到相应的空间分布上。无扰动曲线包括初态松弛、采样起伏和可能的自发响应。",color=MUTED,fontsize=11)
    fig.savefig(DIR/(tag+".png"),dpi=155)
    plt.close(fig)


if __name__=="__main__":
    convergence()
    modes("tilt")
    if (OUT/"ellipse.csv").exists():
        modes("ellipse")


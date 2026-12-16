"""Static summary for the Hill 112³ reference, using only saved fields and diagnostics."""
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from cases4 import OUT
from extensions import plan
from compare4 import rows,series
from data import cube
from plots4 import heading,plt,GRID,MUTED,INK,ORANGE,TEAL,BLUE,save
from sections import plane
from hill import Q


def plot():
    name = "hill112"
    trial = plan()[name]
    h = rows(OUT/name/"history.csv")
    tracks = [r for r in rows(OUT/"baselines.csv") if r["case"]==name]
    if len(h)!=81 or len(tracks)!=5:
        raise ValueError("Reference history incomplete")
    time = series(h,"time_ns")/1000
    end = tracks[-1]
    fig = plt.figure(figsize=(14.4,10.1))
    heading(fig,"静态 FRC    /    Hill 112³      0–1.60 µs",
        "整体形状保持，磁场逐渐出现每圈四次的起伏",
        "纯氢    ·    初始拉长比 1    ·    分离面半径 0.40 m    ·    离子 / 电子温度 750 / 150 eV    ·    每格 64 个宏粒子    ·    主步长 1 ns")

    # Two different sections at the same physical time.
    a = fig.add_axes([.077,.396,.238,.339])
    b = fig.add_axes([.398,.396,.238,.339])
    for ax in (a,b):
        ax.set_aspect("equal")
        ax.set(xlim=(-.44,.44),ylim=(-.44,.44),xticks=[-.4,-.2,0,.2,.4],yticks=[-.4,-.2,0,.2,.4])
        ax.tick_params(labelsize=10)
    axis,field = cube(trial,1600)
    j = len(axis)//2
    density = (field[3,:,j-1,:]+field[3,:,j,:])/(2*Q*1.e21)
    extent = (axis[0]-.5*(axis[1]-axis[0]),axis[-1]+.5*(axis[1]-axis[0]))*2
    colors = LinearSegmentedColormap.from_list("density",["#fcfaf4","#c3e0d8","#4ba698","#0b676a","#082c44"])
    image = a.imshow(density,extent=extent,origin="lower",cmap=colors,vmin=.2,vmax=2.2,interpolation="none")
    a.add_patch(plt.Circle((0,0),.4,fill=False,color=MUTED,lw=1.1,ls="--"))
    a.set(xlabel="z（m）",ylabel="x（m）")
    a.set_title("质子密度  ·  y = 0",loc="left",pad=12)
    side = fig.add_axes([.077,.303,.238,.011])
    bar = fig.colorbar(image,cax=side,orientation="horizontal",ticks=[.2,.7,1.2,1.7,2.2])
    bar.outline.set_visible(False)
    side.tick_params(labelsize=9.8)
    bar.set_label(r"密度（$10^{21}\,\mathrm{m}^{-3}$）",labelpad=4)

    values,radius,*_ = plane(trial)
    limit = 5*np.ceil(np.nanmax(np.abs(values))/5)
    cmap = LinearSegmentedColormap.from_list("field",["#093950","#147e9b","#abd6e1",
                                               "#fcfaf4","#eac094","#d46027","#7f1f14"])
    signed = b.imshow(values,extent=(-.4,.4,-.4,.4),origin="lower",cmap=cmap,
                      vmin=-limit,vmax=limit,interpolation="none")
    b.add_patch(plt.Circle((0,0),radius,fill=False,color=MUTED,lw=.9,ls="--"))
    b.set(xlabel="x（m）",ylabel="y（m）")
    b.set_title("轴向磁场起伏  ·  z = 0.15 m",loc="left",pad=12)
    side = fig.add_axes([.398,.303,.238,.011])
    bar = fig.colorbar(signed,cax=side,orientation="horizontal",ticks=np.linspace(-limit,limit,5))
    bar.outline.set_visible(False)
    side.tick_params(labelsize=9.8)
    bar.set_label("相对同一半径周向平均的变化（mT）",labelpad=4)

    top = fig.add_axes([.704,.535,.253,.2])
    bottom = fig.add_axes([.704,.27,.253,.16])
    for ax in (top,bottom):
        ax.set(xlim=(0,1.6),xticks=[0,.4,.8,1.2,1.6])
        ax.tick_params(labelsize=10)
        ax.grid(axis="y",color=GRID)
        ax.set_axisbelow(True)
    top.set_title("磁场变化幅度（%）",loc="left",pad=12)
    for key,label,color,ls in [("B50_pct","整体",INK,"-"),("B4_pct","n = 4",ORANGE,"-"),
                              ("B1_pct","n = 1",BLUE,"--"),("B2_pct","n = 2",TEAL,":")]:
        top.plot(time,series(h,key),color=color,label=label,ls=ls,lw=2.15)
    top.set_ylim(0,2.)
    top.legend(loc="upper left",ncol=2,fontsize=9.5,columnspacing=.95)
    bottom.set_title("磁力线绕行一圈后的偏移（mm）",loc="left",pad=9)
    for col,label,color in [("median_mm","中位数",BLUE),("p90_mm","90 分位",TEAL)]:
        bottom.plot(series(tracks,"time_ns")/1000,series(tracks,col),color=color,
                    label=label,marker="o",ms=4,lw=2)
    bottom.set(ylim=(0,15),yticks=[0,5,10,15],xlabel="时间（µs）")
    bottom.legend(loc="upper left",ncol=2,fontsize=9.5,columnspacing=.85)

    fig.add_artist(plt.Line2D([.052,.962],[.184,.184],lw=1,color=GRID,transform=fig.transFigure))
    facts = [
        ("中平面反向磁通",f'{float(end["flux_mWb"]):.3f} mWb'),
        ("相对初始磁通的降幅",f'{-float(end["flux_change_pct"]):.3f}%'),
        ("末帧拉长比",f'{float(end["elongation"]):.4f}'),
        ("全过程最大倾角",f'{max(series(h,"tilt_deg")):.3f}°'),
        ("双向完成一圈的起点",f'{end["both"]} / {end["starts"]}')]
    for x,(label,value) in zip(np.linspace(.055,.796,5),facts):
        fig.text(x,.149,label,color=MUTED,fontsize=11.1)
        fig.text(x,.106,value,color=INK,fontsize=17,weight="bold")
    fig.text(.053,.057,"两幅截面都取自 1.60 µs，虚线为初始分离面。密度直接取自网格。磁场变化先扣除初始场，按 5 cm 平滑，左侧两图使用不同切面。",
             fontsize=11,color=MUTED)
    save(fig,"hill112","磁力线使用未平滑的三维场，从 64 个起点向两个方向追踪，每个起点取较大偏移。能完成一圈不代表多圈后仍能回到同一位置。")


if __name__=="__main__":
    plot()

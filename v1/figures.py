"""Rebuild the figures from the analytic solution and the saved WarpX outputs."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from hill import Hill,Q
from plotfile import read_plot

INK="#102f41"
MUTED="#486272"
TEAL="#007673"
BLUE="#175697"
ORANGE="#bf501d"
GRID="#d8e3e4"
PAPER="#fafaf6"
plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["Microsoft YaHei","SimHei","Noto Sans CJK SC","DejaVu Sans"],
                     "axes.unicode_minus":False,"font.size":11,"text.color":INK,"axes.labelcolor":MUTED,
                     "xtick.color":MUTED,"ytick.color":MUTED,"axes.edgecolor":GRID,"axes.titleweight":"bold",
                     "axes.titlesize":14,"axes.titlecolor":INK,"axes.facecolor":PAPER,"figure.facecolor":PAPER,
                     "axes.spines.top":False,"axes.spines.right":False, "legend.frameon":False,"legend.fontsize":10})
ROOT = Path(__file__).resolve().parent
figdir = ROOT / "fig"


def heading(fig,top,title,caption):
    fig.text(.052,.946,top,color=TEAL,fontsize=12,weight="bold")
    fig.text(.052,.876,title,fontsize=24,weight="bold")
    fig.text(.052,.826,caption,color=MUTED,fontsize=12)
    fig.add_artist(Line2D([.052,.962],[.795,.795],lw=1,color=GRID,transform=fig.transFigure))


def plot_model(m):
    fig=plt.figure(figsize=(13.6,8.1))
    heading(fig,"FRC    /    01      静态平衡","拉长比为 1 时，密度峰值在磁零环上",
            "纯氢    ·    离子 750 eV    /    电子 150 eV    ·    分离面半径 0.40 m    ·    轴向全长 0.80 m")
    axis=fig.add_axes([.052,.167,.416,.548])
    axis.set_title("穿过对称轴的截面",loc="left",pad=13)
    coord=np.linspace(-.5,.5,561)
    Z,X=np.meshgrid(coord,coord)
    psi=2*np.pi*m.potential_factor(abs(X),Z)*X**2*1e3
    n=m.density(abs(X),Z)/1e21
    cm=LinearSegmentedColormap.from_list("ion",["#f1f4ef","#dbebe6","#96d2cb","#42ada9","#167d88"])
    im=axis.pcolormesh(Z,X,n,shading="auto",cmap=cm,vmin=.2,vmax=2.,rasterized=True)
    axis.contour(Z,X,psi,levels=[-84,-70,-52,-34,-18,-6],colors=INK,linewidths=1,linestyles="solid")
    axis.contour(Z,X,psi,levels=[6,20,45,78,120,175,240],colors="#829895",linewidths=.85)
    axis.add_patch(plt.Circle((0,0),m.radius,fill=False,edgecolor=ORANGE,lw=2.2))
    axis.axhline(0,color=MUTED,ls=(0,(5,4)),lw=.9)
    axis.scatter([-.4,.4],[0,0],marker="x",c=ORANGE,s=52,zorder=8,lw=2)
    axis.scatter([0,0],[-m.radius/np.sqrt(2),m.radius/np.sqrt(2)],c="white",edgecolors=INK,s=44,zorder=8)
    axis.text(0,0.026,"轴向磁场反转",ha="center",color=INK,fontsize=10)
    axis.text(-.455,.04,"X",color=ORANGE,weight="bold")
    axis.text(.425,.04,"X",color=ORANGE,weight="bold")
    axis.set(xlabel="轴向位置 z  (m)",ylabel="横向位置 x  (m)",aspect="equal",xlim=(-.5,.5),ylim=(-.5,.5))
    cb=fig.colorbar(im,cax=fig.add_axes([.173,.066,.229,.014]),orientation="horizontal",ticks=[.2,.8,1.4,2.])
    cb.set_label(r"离子密度  ($10^{21}\,\mathrm{m}^{-3}$)",labelpad=0)
    _,_,xyz,f=read_plot(ROOT/"runs/reference64/fields/step000000",["rho","Bz"])
    q=xyz[0]
    select=q>=0
    q=q[select]
    j=len(q)
    r=np.linspace(0,.5,551)
    bz=np.where(r<m.radius,m.bc*(2*(r/m.radius)**2-1),m.bc*(2+(m.radius/np.maximum(m.radius,r))**3)/3)
    profiles=[(.525,"中平面的离子密度", r"$10^{21}\,\mathrm{m}^{-3}$",m.density(r,0)/1e21,f["rho"]/(Q*1e21),TEAL),
              (.208,"中平面的轴向磁场", "T",bz,f["Bz"],BLUE)]
    for height,title,units,arr,v,color in profiles:
        ax=fig.add_axes([.566,height,.377,.187])
        ax.set_title(title+"   /   "+units,loc="left",pad=11)
        ax.axvline(.4,color=ORANGE,ls="--",lw=1.1)
        ax.axvline(m.radius/np.sqrt(2),color=MUTED,ls=":",lw=1.)
        ax.grid(axis="y",color=GRID,lw=.8)
        ax.plot(r,arr,c=color,label="解析解",lw=2.1)
        line=v[select,j-1:j+1,j-1:j+1].mean(axis=(1,2))
        ax.scatter(q,line,s=27,facecolors=PAPER,edgecolors=color,lw=1.4,zorder=4,label="WarpX 初始网格")
        ax.set_xlim(0,.5)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        if height>.4:
            ax.legend(loc="upper left",fontsize=9)
            ax.set_ylim(0,2.24)
        else:
            ax.set_xlabel("半径 r  (m)")
            ax.axhline(0,lw=.8,color=MUTED)
    fig.text(.55,.075,"橙色标出分离面，白点为磁零环与截面的交点。",fontsize=11,color=ORANGE)
    fig.text(.55,.038,"黑线是解析磁通等值线。右图圆点取自 64³ 网格最靠近中平面的单元。",fontsize=10,color=MUTED)
    fig.savefig(figdir/"equilibrium.png",dpi=165)
    plt.close(fig)


def timeseries(long_run=False):
    if long_run:
        runs=[("hold48","48³，每格 27 个粒子",TEAL)]
    else:
        runs=[("noise48","48³，每格 8 个粒子",ORANGE),
              ("coarse48","48³，每格 27 个粒子",BLUE),
              ("reference64","64³，每格 27 个粒子",TEAL)]
    fig=plt.figure(figsize=(13.6,8.1))
    if long_run:
        heading(fig,"FRC    /    03      较长时间的对照","无外加扰动时，结构会怎样变化？",
                "48³ 网格    ·    每格 27 个粒子    ·    早期外加电流处理方式    ·    1.20 µs 约为 1.06 个参考阿尔芬时间")
    else:
        heading(fig,"FRC    /    02      三维试跑","检查初始平衡能保持多久",
                "比较相同初态下的磁通、内部磁场变化和密度形变。曲线来自 WarpX 三维输出，每 10 ns 取一次样。")
    configs=[("midplane_reversed_flux_mWb","中平面反向磁通的相对变化  (%)"),
             ("B_relative_RMS_change","初始分离面内磁场的相对均方根变化  (%)"),
             ("density_tilt_deg","密度主轴的倾角  (°)"),
             ("n2_abs","横截面椭圆形变幅度  (%)")]
    for i,(key,title) in enumerate(configs):
        ax=fig.add_axes([.076+.475*(i%2),.513-.323*(i//2),.391,.195])
        ax.set_title(title,loc="left",pad=12,fontsize=13)
        for folder,label,color in runs:
            arr=np.genfromtxt(ROOT/"runs"/folder/"metrics.csv",names=True,delimiter=",")
            y=arr[key]
            if i==0:
                y=100*(y/y[0]-1)
            elif i!=2:
                y=100*y
            t=arr["time_ns"]/(1000 if long_run else 1)
            ax.plot(t,y,"o-",color=color,ms=3.5,lw=1.9,label=label)
            ax.set_xlim(0,t[-1])
        ax.grid(axis="y",color=GRID,lw=.8)
        ax.set_xlabel("时间  (µs)" if long_run else "时间  (ns)",labelpad=2)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.xaxis.set_major_locator(MaxNLocator(6))
        if i==0 and not long_run:
            fig.legend(*ax.get_legend_handles_labels(),loc="lower left",bbox_to_anchor=(.065,.055),ncol=3,fontsize=11)
    if long_run:
        fig.text(.066,.070,"磁通由中平面轴向磁场积分得到。倾角和椭圆形变取自扣除背景后的密度分布。",color=MUTED)
    fig.text(.066,.030,"有限粒子数会产生起伏。倾角或椭圆形变的增大，还需结合不同随机种子、网格和模相位判断。",color=MUTED)
    fig.savefig(figdir/("hold.png" if long_run else "startup.png"),dpi=150)
    plt.close(fig)


if __name__=="__main__":
    figdir.mkdir(exist_ok=True)
    plot_model(Hill())
    timeseries()
    if (ROOT/"runs/hold48/metrics.csv").exists():
        timeseries(True)


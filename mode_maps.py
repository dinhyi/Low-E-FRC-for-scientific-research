"""Signed projection of the actual three-dimensional density response."""
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from matplotlib.colors import LinearSegmentedColormap
from figures import plt,heading,INK,MUTED,PAPER,TEAL
from study_analysis import RUNS,OUT,ROOT
from plotfile import read_plot
from hill import Q


def density_map(tag, suffix, time):
    arr=[]
    for sign in ("_p","_m"):
        name=tag+sign+suffix
        path=RUNS/name/"fields"/f"step{time:06d}"
        _,t,xyz,f=read_plot(path,["rho"])
        if abs(t*1e9-time)>1e-5:
            raise ValueError("Wrong sample")
        arr.append(f["rho"]/Q)
    x,y,z=np.ix_(*xyz)
    delta=(arr[0]-arr[1])/2
    dx=xyz[0][1]-xyz[0][0]
    inside=x*x+y*y+z*z<.44**2
    projection=np.where(inside,delta,0).sum(axis=1 if tag=="tilt" else 2)*dx
    if tag=="ellipse":
        projection=projection.T
    return gaussian_filter(projection,.04/dx)/1e19


def signed_maps(suffix=""):
    fields={}
    times=[0,600,1000,1600]
    tags=["tilt","ellipse"]
    sample="B" if suffix else "A"
    fig=plt.figure(figsize=(13.6,8.15))
    heading(fig,"FRC    /    04      三维密度投影    ·    样本 "+sample,
            "正负扰动相减后，哪些形变仍然可见？",
            "上排沿 y 积分，观察两端向相反方向的偏移。下排沿 z 积分，观察横截面的椭圆形变。")
    cm=LinearSegmentedColormap.from_list("signed",["#164d85","#5fa6be",PAPER,"#e5a16f","#a73927"])
    for i,tag in enumerate(tags):
        fig.text(.044,.571-i*.312,"倾斜" if i==0 else "椭圆",fontsize=13,color=TEAL,weight="bold",ha="center")
        fig.text(.044,.539-i*.312,"n = "+str(i+1),fontsize=11,color=MUTED,ha="center")
        for j,time in enumerate(times):
            d=density_map(tag,suffix,time)
            fields[f"{tag}_{time}ns"]=d
            ax=fig.add_axes([.086+.224*j,.464-.313*i,.183,.265])
            im=ax.imshow(d,origin="lower",extent=(-.8,.8,-.8,.8),vmin=-2,vmax=2,cmap=cm,
                         interpolation="bilinear",aspect="equal")
            ax.add_patch(plt.Circle((0,0),.4,fill=False,color=MUTED,lw=.9,alpha=.8))
            ax.set_xlim(-.46,.46)
            ax.set_ylim(-.46,.46)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)
            if i==0:
                ax.set_title(f"{time/1000:.1f} µs",fontsize=13,color=INK,pad=7)
            if j==0:
                for pos1,pos2 in [((-.39,-.39),(-.19,-.39)),((-.39,-.39),(-.39,-.19))]:
                    ax.annotate("",xy=pos2,xytext=pos1,arrowprops={"arrowstyle":"->","color":INK})
                ax.text(-.18,-.405,"z" if i==0 else "x",fontsize=10)
                ax.text(-.408,-.16,"x" if i==0 else "y",fontsize=10)
    cb=fig.colorbar(im,cax=fig.add_axes([.289,.104,.436,.013]),orientation="horizontal",
                    ticks=[-2,-1,0,1,2],extend="both")
    cb.ax.tick_params(labelsize=9)
    fig.text(.5,.039,r"柱密度差的一半  ($10^{19}\,\mathrm{m}^{-2}$)    ·    圆圈半径 0.40 m    ·    仅为展示做 4 cm 高斯平滑",ha="center",color=MUTED,fontsize=11)
    fig.savefig(ROOT/"study"/"fig"/("maps"+suffix+".png"),dpi=155)
    plt.close(fig)
    np.savez_compressed(OUT/("maps"+suffix+".npz"),**fields)


if __name__=="__main__":
    signed_maps()
    if (RUNS/"ellipse_m_s53"/"lines.json").exists() and (RUNS/"ellipse_p_s53"/"lines.json").exists():
        signed_maps("_s53")


"""Make figures locally from the committed tables. No access to HPC required."""
from compare import EXP, OUT, PATHS, METRICS, TIMES, rows, load
import sys
import numpy as np
sys.path.insert(0, str(EXP.parents[1]/"v1"))
from figures import plt, TEAL, BLUE, MUTED, INK, GRID, ORANGE, PAPER, heading, MaxNLocator, Line2D
from hill import Q

COLORS=[ORANGE,BLUE,TEAL]
LABELS=["无耗散"," $3 \\times 10^{-10}$"," $1 \\times 10^{-9}$"]
STYLES=["-","--","-"]
MARKS=["o","s","^"]
DATA=[load(path) for path in PATHS]


def start(no,title,caption,shape=(2,2)):
    fig,axes=plt.subplots(*shape,figsize=(14.6,9.5))
    heading(fig,"静态 FRC    /    实验 02     ·     V5     /     "+no,title,caption)
    fig.subplots_adjust(left=.085,right=.955,top=.68,bottom=.148,wspace=.29,hspace=.55)
    handles=[Line2D([],[],color=c,ls=ls,lw=2,marker=m,ms=6,label=t)
             for c,ls,m,t in zip(COLORS,STYLES,MARKS,LABELS)]
    fig.legend(handles=handles,loc="center left",bbox_to_anchor=(.05,.753),ncol=3,fontsize=12)
    fig.text(.951,.744,"外围超电阻率（Ω·m³）",ha="right",color=MUTED,fontsize=11)
    return fig,axes.ravel()


def finish(fig,axes,name,note):
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y",color=GRID,lw=.8)
        if ax.get_yscale()=="linear":
            ax.yaxis.set_major_locator(MaxNLocator(nbins=5,min_n_ticks=3))
            ax.ticklabel_format(axis="y",style="plain",useOffset=False)
        ax.set(xlim=(-.065,4.065),xticks=np.arange(0,4.01,.8))
    for ax in axes[len(axes)//2:]:
        ax.set_xlabel("时间（µs）")
    fig.text(.052,.036,note,fontsize=11,color=MUTED)
    fig.savefig(EXP/"fig"/(name+".png"),dpi=150)
    plt.close(fig)


def draw(ax,idx,x,y,dots=True):
    ax.plot(x,y,color=COLORS[idx],lw=1.9 if dots else .95,ls=STYLES[idx] if dots else "-",
            marker=MARKS[idx] if dots else None,ms=6,mec=PAPER,mew=.7,alpha=1 if dots else .87)


def frames(ax,key,unit,title):
    ax.set_title(title,loc="left",pad=8)
    for idx,t in enumerate(DATA):
        draw(ax,idx,np.array(list(t))/1000,[a[key]*unit for a in t.values()])


def limit(ax,y):
    ax.axhline(y,color=MUTED,lw=1.15,ls=(0,(3,3)),zorder=0)


def time_series():
    fig,axes=start("01","全域电磁场极值与质子动能的变化","电场和磁场逐步记录，最低密度每 10 ns 记录，质子动能每 20 ns 记录。")
    for i,path in enumerate(PATHS):
        def read(file):
            return np.loadtxt(path/(file+".csv"),delimiter=",",skiprows=1)
        field=np.vstack([read("extrema_0"),read("extrema_4001")])
        rho,kin=read("rho_bounds"),read("energy")
        draw(axes[0],i,field[:,0]/2000,field[:,5]/1e6,False)
        draw(axes[1],i,field[:,0]/2000,field[:,9],False)
        draw(axes[2],i,rho[:,0]/2000,rho[:,3]/(Q*1e20),False)
        draw(axes[3],i,kin[:,0]/2000,100*(kin[:,2]/kin[0,2]-1),False)
    for ax,title in zip(axes,["全域最大电场（MV/m）","全域最大磁场（T）","最低离子密度（$10^{20}$ m$^{-3}$）","全域质子动能增幅（%）"]):
        ax.set_title(title,loc="left",pad=8)
    for j,val in [(0,.5),(2,1),(3,3)]:
        limit(axes[j],val)
    finish(fig,axes,"history","虚线标明 0.5 MV/m、电荷密度对应的离子数密度下限和 3% 动能增幅。质子动能不代表系统总能量。")


def geometry():
    fig,axes=start("02","短波减弱时，核心是否保持原状？","点表示实际三维快照，连线仅帮助辨认。两组实验各有五帧，无耗散对照有七帧。")
    frames(axes[0],"B_short_rms",1e3,"赤道壳层短波磁场均方根（mT）")
    frames(axes[1],"E_core_max",1e-3,"核心球内最大电场（kV/m）")
    frames(axes[2],"flux_change_pct",-1,"中平面反向磁通降幅（%）")
    frames(axes[3],"elongation",1,"拉长比")
    finish(fig,axes,"geometry","短波取半径 0.60–0.64 m、|z| < 0.24 m 内的横向磁场变化，轴向波长不超过 4 cm。右上图的核心半径为 0.40 m。")


def modes():
    for letter,name,title in [("B","magnetic","磁场"),("N","density","密度")]:
        fig,axes=start("03" if letter=="B" else "04",title+"的方位分量与核心形变",
                       "在半径 0.40 m 的球内分解平滑后的"+title+"变化。幅值以相应初始场的二范数归一化。")
        for ax,n in zip(axes,(1,2,4)):
            frames(ax,f"{letter}{n}_pct",1,f"{title}   n = {n}  幅值（%）")
        if letter=="B":
            frames(axes[3],"tilt_deg",1,"密度主轴倾角（度）")
            limit(axes[3],.15)
        else:
            frames(axes[3],"ellipse_pct",1,"密度截面椭圆度（%）")
        finish(fig,axes,name,"高斯平滑的标准差为 5 cm，仅用于分析。倾角与椭圆度取扣除背景后重新定心的密度二阶矩。")


def closure():
    fig,axes=start("05","三维磁力线绕行一圈后能否回到起点附近？","固定 64 个起点，沿两个方向各追踪一次。偏移取同一起点两个方向较大的值。")
    frames(axes[0],"both_10mm_pct",1,"双向均在 10 mm 内返回（%）")
    limit(axes[0],90)
    frames(axes[1],"p90_mm",1,"完成双向绕行的偏移第 90 百分位（mm）")
    limit(axes[1],10)
    frames(axes[2],"median_mm",1,"完成双向绕行的偏移中位数（mm）")
    frames(axes[3],"both_20mm_pct",1,"放宽到 20 mm 后的双向返回率（%）")
    finish(fig,axes,"returns","未完成双向绕行的起点计入返回率分母，不计入偏移分位数。有限距离的单圈返回率无法直接换算为闭合磁通比例。")


def sensitivity():
    fig,ax=plt.subplots(figsize=(13.8,8.9))
    heading(fig,"静态 FRC    /    实验 02     ·     V5     /     06","两档超电阻率对核心物理量的影响",
            "格内为两档的相对差（%）。青色小于 10%，橙色达到或超过 10%。")
    fig.subplots_adjust(left=.22,right=.95,bottom=.145,top=.72)
    vals={(int(a["time_ns"]),a["quantity"]):float(a["relative_pct"]) for a in rows(OUT/"sensitivity.csv")}
    names=[f"{q}   n = {n}" for q in ["磁场","密度"] for n in [1,2,4]]+["反向磁通幅值","密度主轴倾角","截面椭圆度"]
    for i,k in enumerate(METRICS):
        for j,t in enumerate(TIMES[1:]):
            v=vals[t,k]
            c=ORANGE if v>=10 else TEAL
            ax.add_patch(plt.Rectangle((j-.495,i-.48),.99,.96,fc=c,ec="none",alpha=.095+.22*min(v/50,1)))
            ax.text(j,i,("%.2f" % v) if v>=.01 else "< 0.01",va="center",ha="center",color=c,weight="bold",fontsize=13)
    ax.set(xticks=range(4),xticklabels=[f"{t/1000:.2f} µs" for t in TIMES[1:]],yticks=range(9),yticklabels=names,
           ylim=(8.5,-.5),xlim=(-.5,3.5))
    ax.tick_params(length=0,pad=10,labelsize=12)
    ax.xaxis.tick_top()
    ax.spines[:].set_visible(False)
    fig.text(.053,.051,"相对差以两档绝对值的均值为分母。接近零的本底可能出现很大的相对差，实际幅值见磁场和密度图。",color=MUTED)
    fig.savefig(EXP/"fig/sensitivity.png",dpi=150)
    plt.close(fig)



def radial():
    fig,axes=start("07","剩余异常出现在什么位置？","按球半径分区统计 4.00 µs 的场快照。柱高取 以 10 为底的对数（单元数 + 1），柱顶标出实际单元数。",shape=(1,2))
    rows4=[r for r in rows(OUT/"radial.csv") if int(r["time_ns"])==4000]
    for ax,field,title in zip(axes,["hot","low"],["电场超过 0.5 MV/m","离子密度低于下限"]):
        for j,path in enumerate(PATHS):
            job=rows(path/"jobs.csv")[0]["JobID"]
            group=[r for r in rows4 if r["job"]==job]
            counts=[int(r[field]) for r in group]
            assert len(counts)==6
            x=np.arange(6)+.26*(j-1)
            y=np.log10(1+np.array(counts))
            ax.bar(x,y,.24,color=COLORS[j],alpha=.93)
            for a,b,n in zip(x,y,counts):
                ax.text(a,b+.06,str(n),ha="center",va="bottom",fontsize=9,color=COLORS[j],weight="bold")
        ax.set_title(title,loc="left",pad=12)
        ax.set(xticks=np.arange(6),xticklabels=["0–40","40–50","50–52","52–56","56–76","≥76"],
               ylim=(0,4.12),yticks=np.log10(np.array([1,11,101,1001])),yticklabels=["0","10","100","1000"],
               xlabel="球半径（cm）",ylabel="单元数")
        ax.grid(axis="y",color=GRID,lw=.75)
        ax.set_axisbelow(True)
    fig.text(.052,.037,"半径不超过 50 cm 的电场点没有直接超电阻项。50–56 cm 为平滑过渡区。各区包含的网格点数不同，柱顶数值为计数。",fontsize=11,color=MUTED)
    fig.savefig(EXP/"fig/radial.png",dpi=150)
    plt.close(fig)

if __name__=="__main__":
    time_series()
    geometry()
    modes()
    closure()
    sensitivity()
    radial()

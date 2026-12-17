"""Make figures locally from the committed tables. No access to HPC required."""
from compare import EXP, OUT, PATHS, TIMES, rows, load
import sys
import numpy as np
sys.path.insert(0, str(EXP.parents[1]/"v1"))
from figures import plt, TEAL, BLUE, MUTED, INK, GRID, ORANGE, PAPER, heading, MaxNLocator, Line2D
from hill import Q

COLORS=[ORANGE,BLUE,TEAL]
LABELS=["一阶 · 无耗散","一阶 · 外围耗散","二阶 · 外围耗散"]
STYLES=["-","--","-"]
MARKS=["o","s","^"]
DATA=[load(path) for path in PATHS]


def start(no,title,caption,shape=(2,2)):
    fig,axes=plt.subplots(*shape,figsize=(14.6,9.5))
    heading(fig,"静态 FRC    /    实验 03     ·     V6-a     /     "+no,title,caption)
    fig.subplots_adjust(left=.085,right=.955,top=.68,bottom=.148,wspace=.29,hspace=.55)
    handles=[Line2D([],[],color=c,ls=ls,lw=2,marker=m,ms=6,label=t)
             for c,ls,m,t in zip(COLORS,STYLES,MARKS,LABELS)]
    fig.legend(handles=handles,loc="center left",bbox_to_anchor=(.05,.753),ncol=3,fontsize=12)
    fig.text(.951,.744,"外围满值 $10^{-9}$ Ω·m³",ha="right",color=MUTED,fontsize=11)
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



def high_frequency():
    fig,axes=start("06","分离面外侧的强电场与核心磁场变化","上排单独统计球半径 40–50 cm。下排比较核心的未平滑变化及三维磁力线的返回情况。")
    for ax,k,title,scale in zip(axes,["band_Emax_Vm","band_nmin_m3","B_raw_pct","level20"],
        ["分离面外侧最大电场（MV/m）","分离面外侧最低离子密度（$10^{20}$ m$^{-3}$）",
         "未平滑的核心磁场变化（%）","20% 磁通层双向返回数（共 16 个）"],[1e-6,1e-20,1,1]):
        ax.set_title(title,loc="left",pad=8)
        for i,table in enumerate(DATA):
            draw(ax,i,np.array(TIMES)/1000,[scale*table[t][k] for t in TIMES])
    limit(axes[0],.5)
    limit(axes[1],1.)
    finish(fig,axes,"edge","仅比较共同快照。磁场变化包含大尺度演化和噪声。20% 磁通层靠近分离面，要求两个方向都在 10 mm 以内返回。")


if __name__=="__main__":
    time_series()
    geometry()
    modes()
    closure()
    high_frequency()

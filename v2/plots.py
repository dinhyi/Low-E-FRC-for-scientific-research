"""Report figures, using the stored v2 comparisons and physical Cartesian slices."""
import csv
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from cases import HERE, RUNS
from figures import plt, heading, INK, MUTED, TEAL, BLUE, ORANGE, GRID, PAPER
from plotfile import read_plot

OUT = HERE / "analysis"
FIG = HERE / "fig"
FIG.mkdir(exist_ok=True)
PURPLE = "#80519c"


def read(name):
    with (OUT/name).open(encoding="utf8",newline="") as stream:
        return list(csv.DictReader(stream))


def field(rows,key):
    return np.array([float(r[key]) for r in rows])


def series(data, case):
    return [r for r in data if r["case"] == case]


def page(label, title, caption):
    fig, axes = plt.subplots(2,2,figsize=(14,9.2))
    heading(fig,label,title,caption)
    fig.subplots_adjust(left=.085, right=.955, top=.715, bottom=.134, hspace=.64, wspace=.20)
    for ax in axes.flat:
        ax.grid(axis="y",color=GRID,lw=.7)
        ax.set_axisbelow(True)
    return fig, axes.flat


def finish(fig,name,note):
    fig.text(.054,.026,note,color=MUTED,fontsize=11.5)
    fig.savefig(FIG/(name+".png"),dpi=155)
    plt.close(fig)


def particle_history(data):
    fig, axes = page("静态 FRC    /    01     粒子数与速度分布",
        "增加宏粒子数后，磁场和密度的变化有多大？",
        "40³ 网格，未施加扰动。上排保持原有速度抽样。下排固定每格 64 个宏粒子，单独比较初始速度分布。")
    names = ["free","grid40_p32_s17","grid40_p64_s17","grid40_p128_s17"]
    for ax,key,title in zip(axes[:2],["B_change_pct","density_change_pct"],
                             ["初始球内磁场相对变化（%）","初始球内密度相对变化（%）"]):
        for name,color in zip(names,(ORANGE,PURPLE,BLUE,TEAL)):
            s = series(data,name)
            ax.plot(field(s,"time_ns")/1000,field(s,key),color=color,label=s[0]["ppc"],lw=2)
        ax.set(xlim=(0,1.6),ylim=(0,None),xlabel="时间（µs）")
        ax.set_title(title,loc="left",pad=12)
        ax.legend(loc="upper left",ncol=4,columnspacing=1.2,handlelength=1.6)
    for ax,key,title in zip(axes[2:],["Ti_cell_std_eV","B_change_pct"],
                        ["球内各网格离子温度的标准差（eV）","磁场相对变化，两次独立抽样（%）"]):
        for seed,style,letter in [(17,"-","A"),(53,"--","B")]:
            for suffix,color,method in [("",ORANGE,"原始配对"),("_matched",TEAL,"校正速度")]:
                s = series(data,f"grid40_p64_s{seed}"+suffix)
                ax.plot(field(s,"time_ns")/1000,field(s,key),color=color,ls=style,
                        label=letter+" "+method,lw=1.9)
        temp = key.startswith("Ti")
        ax.set(xlim=(0,.2 if temp else 1.6),ylim=(0,120 if temp else 16),xlabel="时间（µs）")
        if temp:
            ax.set_xticks(np.arange(0,.21,.04))
        ax.set_title(title,loc="left",pad=12)
        ax.legend(loc="lower right" if temp else "upper left",fontsize=10,ncol=2)
    finish(fig,"particles","上排为样本 A，每格 128 个宏粒子仅计算至 0.6 µs。相对变化均与各自初态比较，未经平滑。左下图放大前 0.2 µs。")


def refinement(data):
    fig,axes = page("静态 FRC    /    02     分离面与网格",
        "离散力接近平衡，压力梯度仍可能偏离解析值",
        "上排只计算初始场，检查分离面内外各 5.56 mm 的薄层。下排来自实际三维 WarpX 演化，每格 16 个宏粒子。")
    table = read("edge_scan.csv")
    corrected = [r for r in table if r["density"]=="Poisson"]
    direct = [r for r in table if r["density"]=="Hill"]
    for ax,rows,title in [(axes[0],corrected,"校正密度后，与解析值的偏差（%）"),
                           (axes[1],direct,"局部网格继续加密，未校正密度（%）")]:
        x = field(rows,"equivalent_cells_per_axis")
        for k,label,color in [("pressure_gradient_error_pct","压力梯度",ORANGE),
                              ("pressure_error_pct","压力",BLUE),("B_error_pct","磁场",TEAL)]:
            ax.plot(x,field(rows,k),"o-",ms=4,color=color,label=label,lw=1.9)
        ax.set_title(title,loc="left",pad=12)
        if rows is direct:
            ax.set_xscale("log",base=2)
            ax.set_yscale("log")
            ticks = [40,80,160,320,640,1280,2560]
            ax.set_xticks(ticks,labels=[str(x) for x in ticks])
            ax.set_xlabel("等效每轴格数，仅静态计算")
            ax.legend(loc="lower left")
        else:
            ax.set_xticks(x)
            ax.set(xlabel="每轴格数",ylim=(0,97))
            ax.legend(loc="upper left",ncol=3)
    grid = [r for r in data if r["time_ns"]=="120" and r["substeps"]=="4" and r["ppc"]=="16"]
    ns = field(grid,"grid")
    ax = axes[2]
    ax.set_title("120 ns，初始球内磁场相对变化（%）",loc="left",pad=12)
    for key,label,color in [("B_change_pct","原始磁场",BLUE),("B_filtered_change_pct","5 cm 平滑后",TEAL)]:
        ax.plot(ns,field(grid,key),"o-",label=label,lw=2,color=color,ms=5)
    ax.legend(loc="upper left",ncol=2)
    ax.set(xticks=ns,xlabel="每轴格数",ylim=(0,14))
    ax = axes[3]
    ax.set_title("120 ns，中平面反向磁通（mWb）",loc="left",pad=12)
    ax.plot(ns,field(grid,"flux_mWb"),"o-",lw=2,color=BLUE,ms=5,label="实际三维场")
    ax.axhline(90.7794383552,ls="--",color=MUTED,label="解析初始值")
    ax.set(xticks=ns,xlabel="每轴格数",ylim=(87.9,91.1))
    ax.legend(loc="lower right")
    finish(fig,"grid","右上图使用对数坐标。分离面处解析压力梯度不连续。磁通的收敛速度不能代表局部压力梯度的收敛速度。")


def midplane(name,step):
    _,_,xyz,f = read_plot(RUNS/name/"fields"/f"step{step:06d}",["rho","Bz"])
    return xyz[0],{k:v[:,:,47:49].mean(axis=2).T for k,v in f.items()}


def slices():
    fig = plt.figure(figsize=(13.4,8.65))
    heading(fig,"静态 FRC    /    03     三维场的中平面截面",
            "同一网格上，120 ns 后的局部变化",
            "两组均为 96³ 网格。各列减去自己的初态，取 z = 0 两侧最近两层的平均。圆线标出初始分离面。")
    cm = LinearSegmentedColormap.from_list("diff",["#154875","#5898b9",PAPER,"#e89962","#a22c1e"])
    for j,(case,caption) in enumerate([("grid96_p16_s17","每格 16 个宏粒子   /   原始配对"),
                                       ("grid96_p64_s17_matched","每格 64 个宏粒子   /   校正速度")]):
        a,zero = midplane(case,0)
        _,last = midplane(case,120)
        for i,(key,scale,limit,unit) in enumerate([("Bz",1000,60,"轴向磁场变化（mT）"),
                                                 ("rho",1/(1.602176634e-19*1e20),2.5,r"密度变化（$10^{20}\,\mathrm{m}^{-3}$）")]):
            ax = fig.add_axes([.162+.307*j,.445-.313*i,.275,.283])
            image = ax.pcolormesh(a,a,(last[key]-zero[key])*scale,shading="nearest",
                                  cmap=cm,vmin=-limit,vmax=limit,rasterized=True)
            ax.set(xlim=(-.525,.525),ylim=(-.525,.525),aspect="equal",
                   xticks=[-.4,0,.4],yticks=[-.4,0,.4])
            ax.add_patch(plt.Circle((0,0),.4,fill=False,lw=.9,color=INK))
            if not i:
                ax.set_title(caption,fontsize=12,pad=10)
                ax.set_xticklabels([])
            else:
                ax.set_xlabel("x（m）")
            if not j:
                ax.set_ylabel("y（m）")
            else:
                cax = fig.add_axes([.75,.47-.313*i,.012,.235])
                cb = fig.colorbar(image,cax=cax,extend="both")
                cb.set_label(unit,fontsize=11)
    finish(fig,"midplane","横向和纵向等比例。颜色表示变化的方向与大小，同一排共用色标，超出色标的部分饱和显示。未做空间平滑。")


if __name__ == "__main__":
    rows = read("history.csv")
    particle_history(rows)
    refinement(rows)
    slices()

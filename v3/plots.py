"""Make the static and time-dependent figures without starting the solver."""
import csv
import argparse
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from equilibrium import HERE, Hill, Smooth
from figures import plt, heading, INK, MUTED, TEAL, BLUE, ORANGE, GRID, PAPER
from compare import MODELS, OUT

FIG = HERE/"fig"
FIG.mkdir(exist_ok=True)
CURVES = [(next(iter(MODELS)),"Hill 基准",ORANGE),(list(MODELS)[1],"平滑平衡",TEAL)]


def column(table,key):
    return np.asarray([float(r[key]) for r in table])


def read_rows(path):
    with path.open(newline="",encoding="utf8") as f:
        return list(csv.DictReader(f))


def frame(label,title,sub):
    fig,axes = plt.subplots(2,2,figsize=(14,9.2))
    heading(fig,"静态 FRC    /    第三轮     "+label,title,sub)
    fig.subplots_adjust(left=.086,right=.951,top=.717,bottom=.123,hspace=.64,wspace=.22)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis="y",lw=.7,color=GRID)
    return fig,axes.ravel()


def save(fig,path,note):
    fig.text(.053,.022,note,fontsize=11.4,color=MUTED)
    fig.savefig(path,dpi=160)
    plt.close(fig)


def initial():
    fig,ax = frame("01     连续平衡","平滑压力后，电流峰值移到了分离面内侧",
               "两组都固定赤道半径与轴向半长为 0.40 m，保持相同的密度峰值和温度。下排放大赤道外侧。")
    x,z = np.linspace(0,.478,330),np.linspace(-.505,.505,630)
    X,Z = np.meshgrid(x,z,indexing="ij")
    table = read_rows(OUT/"midplane.csv")
    for (_,label,col),m in zip(CURVES,[Hill(),Smooth()]):
        data = [r for r in table if r["model"]==type(m).__name__]
        F = m.potential_factor(X,Z)
        psi = 2000*np.pi*X**2*F
        ax[0].contour(Z,X,F,levels=[0],colors=[col],linewidths=2)
        ax[0].contour(Z,X,psi,levels=[-80,-50,-20],colors=[col],linewidths=1,linestyles="solid",alpha=.7)
        ax[0].plot([],[],c=col,label=label,lw=2)
        R=column(data,"r_m")
        ax[1].plot(R,column(data,"pressure_Pa")/1000,c=col,lw=2,label=label)
        ax[2].plot(R*1000,-column(data,"dp_dr_Pam")/1e6,c=col,lw=2,label=label)
        ax[3].plot(R*1000,np.abs(column(data,"Jphi_Am2"))/1e6,c=col,lw=2,label=label)
    ax[0].set(xlim=(-.51,.51),ylim=(0,.471),xlabel="轴向位置 z（m）",ylabel="半径 r（m）",aspect="equal")
    ax[0].set_title("分离面与内部磁通等值线",loc="left",pad=11)
    ax[1].set(xlim=(0,.452),ylim=(0,319),xlabel="半径 r（m）")
    ax[1].set_title("赤道总压力（kPa）",loc="left",pad=11)
    ax[1].legend(loc="upper left")
    for a,t in zip(ax[2:],["向外的压力下降率（MPa/m）","环向电流密度的绝对值（MA/m²）"]):
        a.axvspan(362.43,400,facecolor=TEAL,alpha=.075)
        a.axvline(400,ls=":",color=MUTED)
        a.set(xlim=(331,416),ylim=(0,None),xlabel="半径 r（mm）")
        a.set_title(t,loc="left",pad=11)
        a.legend(loc="upper left",fontsize=10)
    save(fig,FIG/"equilibrium.png","粗线为分离面，细线为 −20、−50、−80 mWb。浅绿色为平滑模型的赤道压力过渡区。两种模型均由压力与磁场共同满足平衡。")


def grid():
    fig,ax = frame("02     网格分辨率","初始力平衡与分离面的空间分辨率",
         "上排比较全域实际交错网格。下排按各自分离面定位，取分离面内外各 5.56 mm 和各 50 mm 两个区域。")
    table = read_rows(OUT/"grid.csv")
    for (_,label,col),name in zip(CURVES,("Hill","Smooth")):
        for a,thickness,key,scale,title in zip(ax,[50,50,5.56,50],
               ["pressure_error_pct","E_kinetic_error_pct","gradient_error_rms_Pam","gradient_error_rms_Pam"],
               [1,1,1e-6,1e-6],
               ["磁力与压力梯度之差（%）","欧姆电场相对离子平衡电场的偏差（%）",
                "薄层压力梯度的均方根误差（MPa/m）","宽层压力梯度的均方根误差（MPa/m）"]):
            data = [r for r in table if r["model"]==name and round(float(r["half_band_mm"]),2)==thickness]
            xs = column(data,"grid")
            a.plot(xs,column(data,key)*scale,"o-",c=col,ms=5,lw=1.8,label=label)
            a.set(xticks=xs,xlabel="每轴格数")
            a.set_title(title,loc="left",pad=11)
    for a in ax:
        a.set_ylim(bottom=0)
        a.legend(loc="lower left",ncol=2,fontsize=10)
    save(fig,FIG/"mesh.png","压力梯度的误差与分母有关。下排将误差换算为物理单位，避免分离面处的压力梯度趋于零时相对误差被放大。")


def evolution():
    fig,axes = frame("03     无扰动演化","同一网格上，两组 FRC 如何偏离初态？",
            "96³ 网格，每格 64 个宏粒子。两组都采用校正的速度分布，时间步 1 ns，每 20 ns 输出一次。")
    table = read_rows(OUT/"history.csv")
    for a,key,title in zip(axes,["B_sphere_pct","B_5cm_pct","n_sphere_pct","flux_change_pct"],
          ["初始球内磁场相对变化（%）","按 5 cm 尺度平滑后的磁场变化（%）",
           "初始球内密度相对变化（%）","中平面反向磁通相对初态的变化（%）"]):
        for case,label,col in CURVES:
            rows = [r for r in table if r["case"]==case]
            a.plot(column(rows,"time_ns")/1e3,column(rows,key),c=col,lw=1.85,label=label)
        a.set(xlim=(0,1.6),xlabel="时间（µs）")
        a.set_title(title,loc="left",pad=11)
        a.legend(loc="best",ncol=2,fontsize=10)
    save(fig,FIG/"evolution.png","同一固定球形区域的半径为 0.40 m。初始磁通不同，右下图各自归一化。右上图只在分析时平滑，求解时未作该处理。")


def maps():
    fig = plt.figure(figsize=(15,8.5))
    heading(fig,"静态 FRC    /    第三轮     04     纵截面","磁场变化集中在哪里？",
           "y = 0 处的轴向磁场减去各自初态。两组共用色标，曲线标出各自初始分离面。")
    cm = LinearSegmentedColormap.from_list("diff",["#104b77","#6196bd",PAPER,"#e7a077","#ae3321"])
    v = (np.arange(96)+.5)/60-.8
    X,Z = np.meshgrid(v,v,indexing="ij")
    data = np.load(OUT/"slices.npz")
    times=[120,400,800,1600]
    def delta(name,t):
        return 1000*(data[f"{name}_{t}_Bz"]-data[f"{name}_0_Bz"])
    values = [abs(delta(name,t))[np.hypot(X,Z)<.46] for name in MODELS for t in times]
    lim = np.ceil(np.percentile(np.concatenate(values),99.65)/10)*10
    for i,((case,label,col),m) in enumerate(zip(CURVES,[Hill(),Smooth()])):
        fig.text(.046,.612-.32*i,label,rotation=90,ha="center",va="center",color=col,fontsize=13,weight="bold")
        for j,t in enumerate(times):
            a = fig.add_axes([.066+j*.216,.453-i*.321,.204,.294])
            image = a.pcolormesh(Z,X,delta(case,t),cmap=cm,vmin=-lim,vmax=lim,shading="nearest",rasterized=True)
            a.contour(Z,X,m.potential_factor(abs(X),Z),levels=[0],linewidths=.9,colors=[INK])
            a.set(aspect="equal",xticks=[-.4,0,.4],yticks=[-.4,0,.4],xlim=(-.46,.46),ylim=(-.46,.46))
            if i==0:
                a.set_title(f"{t/1000:.2f}  µs",fontsize=13,pad=8)
                a.set_xticklabels([])
            if j:
                a.set_yticklabels([])
    bar = fig.colorbar(image,cax=fig.add_axes([.936,.208,.012,.469]),extend="both")
    bar.ax.set_title("mT",fontsize=11)
    save(fig,FIG/"slices.png","横轴 z（m），纵轴 x（m）。取中心两层平均，不做空间平滑。颜色超出色标时饱和。图中显示局部磁场变化，不能直接据此判断磁面是否闭合。")


def shape_and_lines():
    fig, axes = frame("05     形状与三维磁力线", "没有施加扰动时，形状和磁力线偏移了多少？",
                      "上排取扣除背景后的密度二阶矩。下排从相同的 64 个位置出发，沿正反两个方向各追踪一圈，取偏移较大的一侧。")
    history = read_rows(OUT/"history.csv")
    traces = read_rows(OUT/"field_lines.csv")
    panels = [
        (history, "tilt_deg", "密度主轴与装置轴的夹角（°）"),
        (history, "ellipse_pct", "横截面密度的椭圆度（%）"),
        (traces, "median_mm", "返回位置与起点的距离 · 中位数（mm）"),
        (traces, "p90_mm", "返回位置与起点的距离 · 第 90 百分位（mm）"),
    ]
    for ax, (data, key, title) in zip(axes, panels):
        for case, label, color in CURVES:
            rows = [row for row in data if row["case"] == case]
            values = [float(row[key]) if row[key] else np.nan for row in rows]
            ax.plot(column(rows, "time_ns")/1e3, values, color=color,
                    marker="o" if data is traces else None, markersize=4, lw=1.8, label=label)
        ax.set(xlim=(0, 1.6), ylim=(0, None), xlabel="时间（µs）")
        ax.set_title(title, loc="left", pad=11)
        ax.legend(loc="best", ncol=2, fontsize=10)
    save(fig, FIG/"shape.png", "下排只统计两个方向都再次穿过中平面内侧的起点。能绕行一圈不等于回到原点，也不能据此确定长期约束。")


def azimuth():
    fig, axes = frame("06     方位分解", "末期的磁场变化沿圆周呈四次起伏",
                      "上排比较各分量的幅度，均以初始磁场为参照。下排给出 1.60 µs 的方位分布。所有面板均采用 5 cm 高斯平滑。")
    spectrum = read_rows(OUT/"azimuth.csv")
    circle = read_rows(OUT/"circle.csv")
    for offset, (case, label, color) in zip((-.19, .19), CURVES):
        data = [row for row in spectrum
                if row["case"] == case and row["nz"] == "96" and row["sigma_mm"] == "50"]
        for ax, mode in zip(axes[:2], (0, 4)):
            amplitude = column(data, "total_rms_pct")*np.sqrt(column(data, f"n{mode}_share_pct")/100)
            ax.plot(np.r_[0, column(data, "time_ns")/1000], np.r_[0,amplitude],
                    "o-", color=color, lw=1.9, markersize=4, label=label)
            ax.set(xlim=(0,1.6), ylim=(0,3.95), xlabel="时间（µs）")
        modes = np.arange(9)
        share = [float(data[-1][f"n{k}_share_pct"]) for k in modes]
        axes[2].bar(modes+offset, share, width=.37, color=color, label=label)
        ring = [row for row in circle if row["case"] == case]
        axes[3].plot(column(ring,"phi_deg"), column(ring,"delta_Bz_mT"), color=color,
                     lw=1.9, label=label)
    axes[2].set(xticks=modes, xlabel="方位模数 n", ylim=(0,93))
    axes[3].set(xlim=(0,360), ylim=(-43,40), xticks=np.arange(0,361,45), xlabel="从 x 轴起算的方位角（°）")
    axes[3].axhline(0, lw=.8, color=MUTED)
    for ax, title in zip(axes, [
            "轴对称分量 n = 0（%）", "每圈四次起伏的分量 n = 4（%）",
            "各分量占磁场变化平方积分的比例（%）", "中平面半径 0.34 m 处的轴向磁场变化（mT）"]):
        ax.set_title(title, loc="left", pad=11)
        ax.legend(loc="upper left", ncol=2, fontsize=10)
    save(fig, FIG/"azimuth.png", "前三图在半径 0.40 m 的球内对三个磁场分量积分。右下图只展示一条圆周。四次起伏的来源仍需用不同网格和粒子加载复核。")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--initial",action="store_true")
    args=cli.parse_args()
    initial()
    grid()
    if not args.initial:
        evolution()
        maps()
        shape_and_lines()
        azimuth()

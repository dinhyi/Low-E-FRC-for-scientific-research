"""Plot control runs directly from their time-resolved field diagnostics."""
import argparse
import numpy as np
from cases4 import OUT
from compare4 import rows,series
from plots4 import frame,save,TEAL,ORANGE,BLUE,MUTED,INK,PROFILES,GRID,heading,plt

SPECS = {
    "time":(
        "04     时间步长","把离子步长和磁场子步分开检查",
        "上排比较 n = 4 的磁场变化。下排放大相对于原时间步长的差值，正值表示比原来更强。图例依次给出主步长和单个磁子步。",
        [("96_1600","1 / 0.25 ns",INK,"-"),("_half_2","0.5 / 0.25 ns",ORANGE,"--"),("_half","0.5 / 0.125 ns",TEAL,":")],
        "每组均为 96³，初始粒子和网格保持不变。差值以百分点表示。磁子步长度来自运行日志中每个主步实际完成的子步数。"),
    "seeds":(
        "05     粒子抽样","更换随机数后，四次起伏是否还在相同位置？",
        "上排比较磁场变化的幅度。下排把三种抽样的复数分量两两比较，保留相位。相似度接近 1 表明波峰的位置和空间分布都接近。",
        [("96_1600","种子 17",INK,"-"),("_seed53","种子 53",ORANGE,"--"),("_seed101","种子 101",TEAL,":")],
        "同一位置、权重和加载方法，改变速度抽样的随机种子。下排纵轴已放大。初期信号较弱，相似度容易波动。重复出现的扰动也可能来自离散误差。"),
    "loading":(
        "06     粒子加载","位置和速度分别改变后，磁场和密度怎样变化？",
        "两次随机改变格内位置，并与规则放宽间距作比较。橙线取消速度二阶矩和尾部校正。各组初始电荷密度、磁场和电场一致。",
        [("96_1600","原加载",INK,"-"),("_jitter","随机位置 1",BLUE,"--"),
         ("_jitter2","随机位置 2","#7552a2",(0,(4,1,1,1))),
         ("_spread","规则加宽",TEAL,"-."),("_paired","速度只配对",ORANGE,":")],
        "上、下排分别按初始磁场和密度归一化。改变位置后重新计算粒子权重，所以加权校正后的实际速度与原组略有差异。"),
    "particles":(
        "07     粒子总数","固定粒子位置和速度后再比较网格",
        "橙线把 96³ 的全部粒子放到粗网格，微调其权重以保持粗网格的初始电荷密度。黑线、绿线分别是原 64³ 和 96³ 结果。",
        [("64","64³ · 64 个/格",INK,"-"),("64_same_particles","64³ · 216 个/格",ORANGE,"--"),("96_1600","96³ · 64 个/格",TEAL,":")],
        "后两组各有 56,623,104 个宏粒子，位置和速度逐个相同。温度二阶矩原本在 96³ 上校正，换到粗网格后仍会产生格内温度起伏。"),
}


def label_axis(ax,title):
    ax.set_title(title,loc="left",pad=10)
    ax.set(xlim=(0,1.6),xlabel="时间（µs）")


def summary():
    """Use the same reference for all rows to make sign and magnitude comparable."""
    controls = [
        ("112","网格从 96³ 加密到 112³"),
        ("_half_2","只把主步长减半"),
        ("_half","主步和磁场子步同时减半"),
        ("_seed53","速度抽样换为种子 53"),
        ("_seed101","速度抽样换为种子 101"),
        ("_paired","保留速度配对，取消矩校正"),
        ("_spread","规则放宽格内间距"),
        ("_jitter","随机放宽格内间距"),
        ("_jitter2","再次随机放宽格内间距"),
    ]
    data = {r["case"]:float(r["B4_end_pct"]) for r in rows(OUT/"comparison.csv")}
    effects = {p: [100*(data[p+tag]/data[p+"96_1600"]-1) for tag,label in controls]
               for p,_,_ in PROFILES}
    values = np.array(list(effects.values()))
    lo = min(-.5,values.min())
    hi = max(.5,values.max())
    pad = (hi-lo)*.23
    fig,axes = plt.subplots(1,2,figsize=(14.2,8.65))
    heading(fig,"静态 FRC    /    第四轮     主要对照","分别改变一项设置，四次起伏变了多少？",
        "比较 1.60 µs 时的磁场第四分量。每列都以原来的 96³、每格 64 个宏粒子、主步长 1 ns、速度种子 17 为基准。")
    fig.subplots_adjust(left=.255,right=.956,top=.696,bottom=.167,wspace=.12)
    y = np.arange(len(controls))
    for j,(ax,(p,label,color)) in enumerate(zip(axes,PROFILES)):
        ax.set_title(label+f'    ·    基准幅度 {data[p+"96_1600"]:.3f}%',loc="left",pad=14)
        ax.set(xlim=(lo-pad,hi+pad),ylim=(len(y)-.45,-.55),xlabel="相对基准的变化（%）",yticks=y)
        ax.set_yticklabels([label for _,label in controls] if j==0 else [])
        ax.tick_params(axis="y",pad=11,length=0,labelsize=11.4)
        ax.spines["left"].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x",color=GRID,lw=.7,ls=":")
        for row in (.5,2.5,4.5):
            ax.axhline(row,color=GRID,lw=.85)
        ax.axvline(0,lw=1.05,color=MUTED)
        for k,value in enumerate(effects[p]):
            ax.plot([0,value],[k,k],lw=3.1,color=color,solid_capstyle="round")
            ax.plot(value,k,"o",ms=6.5,color=color)
            positive = value>=0
            ax.annotate(f"{value:+.2f}%",(value,k),xytext=(9 if positive else -9,0),
                        ha="left" if positive else "right",va="center",textcoords="offset points",
                        fontsize=10.3,color=INK)
    save(fig,"summary","负值表示比基准弱，正值表示比基准强。网格组固定每格粒子数，粒子总数随之变化。改变粒子间距时重算权重，保持初始电荷沉积一致。")


def control(key):
    section,title,subtitle,spec,note = SPECS[key]
    fig,a = frame(section,title,subtitle)
    for j,(p,label,_) in enumerate(PROFILES):
        histories = [rows(OUT/(p+suffix)/"history.csv") for suffix,*_ in spec]
        time = series(histories[0],"time_ns")*.001
        for i,((suffix,legend,color,ls),table) in enumerate(zip(spec,histories)):
            vals = series(table,"B4_pct")
            a[j].plot(time,vals,color=color,ls=ls,lw=2.3,label=legend)
            if key=="time":
                if i>0:
                    a[2+j].plot(time,vals-series(histories[0],"B4_pct"),ls=ls,color=color,lw=2)
            elif key!="seeds":
                a[2+j].plot(time,series(table,"N4_pct"),ls=ls,color=color,lw=2)
        label_axis(a[j],label+" · n = 4 磁场变化（%）")
        columns = {"particles":1,"loading":2}.get(key,3)
        a[j].legend(ncol=columns,loc="upper left",fontsize=9.5,columnspacing=1.1)
        if key=="seeds":
            from effects import load,plan,overlap,combinations
            tests = [load(plan()[p+name]) for name,*_ in spec]
            for (l,r),(_,_,color,ls) in zip(combinations(tests,2),spec):
                cosine = [overlap(l.b[i],r.b[i],l.w)["cosine"] for i in range(1,len(time))]
                a[2+j].plot(time[1:],cosine,color=color,ls=ls,lw=2,label=f"{l.trial.seed} 和 {r.trial.seed}")
            a[2+j].set_ylim(.75,1.015)
            a[2+j].legend(ncol=3,loc="lower right",fontsize=9.4,columnspacing=1.1)
            label_axis(a[2+j],label+" · 三维空间相似度")
        elif key=="time":
            label_axis(a[2+j],label+" · 相对 1 ns 组的幅度差（百分点）")
            a[2+j].axhline(0,color=MUTED,lw=.75)
            a[2+j].ticklabel_format(style="sci",scilimits=(-3,3),axis="y",useMathText=True)
        else:
            label_axis(a[2+j],label+" · n = 4 密度变化（%）")
    for pair in [a[:2],a[2:]]:
        ymax = max(ax.get_ylim()[1] for ax in pair)
        ymin = min(0.,min(ax.get_ylim()[0] for ax in pair))
        if key=="time" and pair[0] is a[2]:
            for ax in pair:
                ax.set_ylim(1.1*ymin,1.1*ymax)
        elif not (key=="seeds" and pair[0] is a[2]):
            for ax in pair:
                ax.set_ylim(0,1.12*ymax)
    save(fig,key,note)


def boundary(p):
    label = "平滑平衡" if p=="smooth" else "Hill 基准"
    fig,a = frame("08     周期边界","保持格距不变，把周期边界向外移动 20 cm",
            label+"   ·   同一批内部粒子、同一 25 mm 格距。仅扩大计算域，新增区域填入背景等离子体。两列在各自平衡轴周围分解。")
    for j,suffix in enumerate(("","_body")):
        for k,mode in enumerate((4,3)):
            ax = a[2*k+j]
            for tail,legend,color,ls in [("","边界 ±0.8 m",BLUE,"-"),("_wide","边界 ±1.0 m",ORANGE,"--")]:
                table = rows(OUT/(p+"64"+suffix+tail)/"history.csv")
                ax.plot(series(table,"time_ns")*.001,series(table,f"B{mode}_pct"),
                         color=color,ls=ls,lw=2.1,label=legend)
            label_axis(ax,["沿网格轴","沿体对角线"][j]+f" · n = {mode} 磁场变化（%）")
            ax.legend(loc="upper left",ncol=2)
    for pair in (a[:2],a[2:]):
        maximum = max(ax.get_ylim()[1] for ax in pair)
        for ax in pair:
            ax.set_ylim(0,1.2*maximum)
    save(fig,"boundary_"+p,"两种边界距离均采用周期条件。若同列两条曲线接近，说明在本次距离调整和 1.60 µs 时间内，这项边界变化对所测分量的影响较小。")


def response(n,diagonal=False):
    table = rows(OUT/"response.csv")
    phases = rows(OUT/"response_phases.csv")
    tag = "smooth"+(str(n) if n!=96 else "96_1600")
    if diagonal:
        tag += "_body"
    orientation = "体对角线" if diagonal else "网格轴"
    fig,a = frame("09     主动施加微扰","给密度加上方向相反的四次起伏，观察两次演化的差别",
            f"平滑平衡   ·   {n}³   ·   沿{orientation}    局部密度初始增减最多 1%。正负两次模拟的差取一半，分离随扰动反号的响应。两种方位相差 22.5°。")
    for wave,label,color in [("cos","余弦",TEAL),("sin","正弦",ORANGE)]:
        data = [r for r in table if r["case"]==tag and r["phase"]==wave and float(r["input_pct"])==1.]
        time = series(data,"time_ns")*.001
        for i,key in enumerate(("N4_gain","B4_response_pct","B4_even_over_response")):
            a[i].plot(time,series(data,key),label=label,color=color,lw=2)
    a[0].axhline(1,ls=":",lw=1,color=MUTED)
    data = [r for r in phases if r["case"]==tag and float(r["input_pct"])==1.]
    a[3].plot(series(data,"time_ns")*.001,series(data,"overlap"),color=INK,lw=2)
    for i,label in enumerate(["密度响应相对初始幅度的倍数","磁场响应占初始磁场的百分比（%）",
                            "两次平均值偏离无扰动组的幅度 / 磁场响应幅度","两种起伏方向的磁场响应相似度（允许转动）"]):
        label_axis(a[i],label)
        a[i].set_ylim(0,1.07 if i==3 else a[i].get_ylim()[1]*1.10)
        if i<3:
            a[i].legend(ncol=2,loc="best")
    save(fig,tag.replace("smooth","response"),"左下比值大时，非线性效应或抽样差异可能影响相减结果。右下只比较空间分布，还需单独核对转角。密度扰动包含多种动力学响应。")


def compare_axes():
    data = rows(OUT/"response.csv")
    fig,a = frame("12     改变扰动相对网格的方向","把平衡与初始密度微扰一起转动，比较等离子体的响应",
        "每组局部密度增减最多 1%。先取正负两次之差的一半，再计算第四分量。实线、虚线分别表示余弦、正弦输入，两者相差 22.5°。")
    for j,n in enumerate((64,80)):
        for suffix,color,tag in [("",TEAL,"网格轴"),("_body",ORANGE,"体对角线")]:
            for phase,style in [("cos","-"),("sin","--")]:
                table = [r for r in data if r["case"]==f"smooth{n}"+suffix
                         and r["phase"]==phase and float(r["input_pct"])==1.]
                if len(table)!=81:
                    raise ArithmeticError("Missing pair: "+str((n,suffix,phase)))
                time = series(table,"time_ns")*.001
                for row,key in enumerate(("N4_gain","B4_response_pct")):
                    a[j+2*row].plot(time,series(table,key),color=color,ls=style,lw=2.1,
                        label=tag if phase=="cos" else None)
        a[j].axhline(1.,ls=":",lw=.9,color=MUTED)
        label_axis(a[j],f"{n}³ · 密度响应相对初始幅度的倍数")
        label_axis(a[j+2],f"{n}³ · 磁场响应相对初始磁场的幅度（%）")
    for pair in (a[:2],a[2:]):
        maximum = 1.22*max(ax.get_ylim()[1] for ax in pair)
        for ax in pair:
            ax.set_ylim(0,maximum)
            ax.legend(loc="upper left",ncol=2)
    save(fig,"response_axes","密度响应为 1 表示与初始密度扰动等强。初始时两次磁场完全相同。改变方向后，每组仍以自身的初始平衡轴为准，未对等离子体施加倾斜。")


def scales():
    data = rows(OUT/"response_scales.csv")
    fig,a = frame("11     扰动幅度","初始扰动加倍，磁场和密度响应也会加倍吗？",
        "在平滑 64³ 平衡上，把每一对正负扰动的差除以两倍的初始扰动幅度。下图给出与 1% 组的相对差异，包含强度、形状和方位。")
    for i,wave in enumerate(("cos","sin")):
        for amp,color in ((.5,TEAL),(2.,ORANGE)):
            sel = [r for r in data if r["case"]=="smooth64" and r["phase"]==wave and float(r["input_pct"])==amp]
            if not sel:
                raise ValueError((wave,amp))
            t = series(sel,"time_ns")/1000
            for ax,field in [(a[i],"B"),(a[i+2],"N")]:
                ax.plot(t,series(sel,field+"_normalized_difference_pct"),
                        color=color,label=f"{amp:g}% 与 1%",lw=2)
        for j,kind in enumerate(("磁场","密度")):
            ax = a[i+2*j]
            label_axis(ax,("余弦" if i==0 else "正弦")+f" · {kind}响应相对差异（%）")
            ax.legend(loc="upper left",ncol=2)
    for pair in (a[:2],a[2:]):
        ymax = 1.06*max(ax.get_ylim()[1] for ax in pair)
        for ax in pair:
            ax.set_ylim(0,ymax)
    save(fig,"response_scales","若响应与初始扰动幅度成正比，归一化后的差异应接近零。当 1% 组的响应很弱时，即使绝对差异很小，相对差异也可能很大。")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("figures",nargs="+")
    for key in parser.parse_args().figures:
        if key=="summary":
            summary()
        elif key=="compare_axes":
            compare_axes()
        elif key=="scales":
            scales()
        elif key.startswith("boundary_"):
            boundary(key.split("_")[1])
        elif key.startswith("response"):
            response(int(key[8:].removesuffix("_body")),key.endswith("_body"))
        else:
            control(key)

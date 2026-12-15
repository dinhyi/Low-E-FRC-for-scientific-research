"""Does a single, fixed, steadily growing spatial pattern describe the signal?"""
import numpy as np

from cases4 import OUT
from extensions import plan
from compare4 import load,series,overlap
from data import write_csv
from plots4 import frame,save,PROFILES,TEAL,BLUE,INK,MUTED,ORANGE


def window(d,start,end):
    sel = (d.t>=start)&(d.t<=end)
    t = d.t[sel]*.001
    amplitude = series(d.table,"B4_pct")[sel]
    span = t[-1]-t[0]
    rate = (np.log(amplitude[-1])-np.log(amplitude[0]))/span
    line = np.polyfit(t,np.log(amplitude),1)
    log_error = np.log(amplitude)-np.polyval(line,t)
    c = d.b[sel]*np.sqrt(d.w)
    modes = c.reshape(len(t),-1)
    unit = modes/np.linalg.norm(modes,axis=1)[:,None]
    gram = unit.conj()@unit.T
    # Every frame gets unit weight. A single complex shape allows a different
    # global phase AND amplitude at every snapshot, with no growth assumption.
    eigenvalues = np.linalg.eigvalsh(gram)
    share = eigenvalues[-1]/len(t)
    phase = -np.unwrap(np.angle(gram[0]))*180/np.pi/4
    similarity = overlap(d.b[sel][0],d.b[sel][-1],d.w)
    return dict(case=d.trial.name,begin_ns=start,end_ns=end,A4_start_pct=amplitude[0],
              A4_end_pct=amplitude[-1],log_ratio_rate_per_us=rate,log_fit_rate_per_us=line[0],
              max_log_error=abs(log_error).max(),shape_fraction_pct=100*share,
              unwrapped_angle_change_deg=phase[-1],min_overlap_with_first=min(abs(gram[0])),
              endpoint_overlap=similarity["overlap"],endpoint_cosine=similarity["cosine"])


def compare():
    table = []
    for tr in plan().values():
        if tr.factor!="controlled_n4" and (OUT/tr.name/"modes.npz").exists():
            d = load(tr)
            for start,end in [(20,400),(400,800),(800,1200),(1200,1600),(400,1600),(800,1600)]:
                table.append(window(d,start,end))
    write_csv(OUT/"time_windows.csv",table)
    return table


def draw(table):
    fig,a = frame("10     增长过程","起伏的空间形状逐渐稳定，幅度的相对增速在变",
        "把演化分成三个等长区间。上排给出每段幅度比的自然对数除以区间长度，下排比较同一段起点和终点的空间分布。")
    for j,(p,label,_) in enumerate(PROFILES):
        for n,color in zip((64,80,96,112),(ORANGE,"#bd8211",TEAL,BLUE)):
            key = p+("96_1600" if n==96 else str(n))
            rows = [q for q in table if q["case"]==key and q["begin_ns"]>=400 and q["end_ns"]-q["begin_ns"]==400]
            if not rows:
                continue
            for k,column in enumerate(["log_ratio_rate_per_us","endpoint_overlap"]):
                a[j+2*k].plot(np.arange(3),[v[column] for v in rows],lw=2,marker="o",ms=5,
                                label=f"{n}³",color=color)
        for k,title in enumerate(["相对增速（1/µs）","空间相似度（允许整体转动）"]):
            ax = a[j+2*k]
            ax.set_title(label+" · "+title,loc="left",pad=10)
            ax.set(xticks=[0,1,2],xticklabels=["0.4–0.8","0.8–1.2","1.2–1.6"],xlabel="时间区间（µs）")
            ax.legend(loc="upper right" if k==0 else "lower right",ncol=2)
    for ax in a[:2]:
        ax.set_ylim(0,1.1*max(q["log_ratio_rate_per_us"] for q in table if q["begin_ns"]==400 and q["end_ns"]==800))
    for ax in a[2:]:
        ax.set_ylim(min(.8,min(v.get_ylim()[0] for v in a[2:])),1.01)
    save(fig,"time_windows","稳定的空间形状也可能来自持续的数值驱动。这里的增速只描述给定 0.4 µs 时间段，不能直接用于推算物理不稳定性的增长率。")


if __name__=="__main__":
    draw(compare())

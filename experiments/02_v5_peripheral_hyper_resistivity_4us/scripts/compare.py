"""Three-way comparisons from small experiment tables only."""
from pathlib import Path
import csv
import json
import numpy as np

EXP = Path(__file__).resolve().parents[1]
OUT = EXP/"results"
NAMES = ("baseline","eta3e-10","eta1e-9")
PATHS = (EXP.parent/"01_v5_baseline_4us/results", OUT/NAMES[1], OUT/NAMES[2])
TIMES = (0,1600,2400,3200,4000)
METRICS = "B1_pct B2_pct B4_pct N1_pct N2_pct N4_pct flux_mWb tilt_deg ellipse_pct".split()


def rows(path):
    with path.open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def export(name, table):
    with (OUT/name).open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f, list(table[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)


def relative(x,y):
    return 200*abs(x-y)/(abs(x)+abs(y)) if x or y else 0.


def load(path):
    tab={}
    for name in ("grid","shell","returns","checkpoints"):
        for row in rows(path/(name+".csv")):
            ns=int(row.pop("time_ns"))
            t=tab.setdefault(ns,{})
            for k,v in row.items():
                if v:
                    assert k not in t or t[k]==float(v)
                    t[k]=float(v)
    return tab


def main():
    sets=[load(path) for path in PATHS]
    assert all(set(TIMES).issubset(t) for t in sets)
    comparison=[]
    for ns in TIMES[1:]:
        for k in METRICS:
            z,x,y=[s[ns][k] for s in sets]
            comparison.append(dict(time_ns=ns,quantity=k,baseline=z,eta3e_10=x,eta1e_9=y,
                                   abs_gap=abs(x-y),relative_pct=relative(x,y),
                                   low_vs_control_pct=relative(x,z),high_vs_control_pct=relative(y,z),
                                   within_10pct=int(relative(x,y)<10.)))
    export("sensitivity.csv",comparison)
    summary=[]
    joint=all(r["within_10pct"] for r in comparison)
    for name,path,tab in zip(NAMES,PATHS,sets,strict=True):
        stats=json.loads((path/"summary.json").read_text())
        kin=np.loadtxt(path/"energy.csv",delimiter=",",skiprows=1)[:,2]
        growth=100*(kin.max()/kin[0]-1)
        peak=max(a['peak_to_date_E_Vm'] for a in tab.values())
        np.testing.assert_allclose(peak, stats["E_max_Vm"])
        loss=max(-a['flux_change_pct'] for a in tab.values())
        ret=min(a['both_10mm'] for a in tab.values())
        tilt=max(a['tilt_deg'] for a in tab.values())
        end=tab[4000]
        outer=peak<5e5 and growth<3
        core=loss<1 and ret>=58
        summary.append(dict(group=name,job=stats["job"],max_E_MVm=peak/1e6,
                            max_B_T=stats["B_max_T"],min_n_m3=stats["min_n_m3"],
                            max_growth_pct=growth,final_growth_pct=stats["energy_growth_pct"],
                            over_steps=stats["count_over_500k"],low_records=stats["density_samples_below_floor"],
                            max_hot_cells=int(max(a["hot"] for a in tab.values())),
                            max_low_cells=int(max(a["below"] for a in tab.values())),
                            short_mT=1000*end["B_short_rms"],
                            short_decrease_pct=100*(1-end["B_short_rms"]/sets[0][4000]["B_short_rms"]),
                            max_flux_loss_pct=loss,final_flux_mWb=end["flux_mWb"],
                            final_elongation=end["elongation"],max_tilt_deg=tilt,
                            min_return=int(ret),final_return=int(end["both_10mm"]),
                            outer_limits=int(outer),flux_return_limits=int(core),
                            tilt_warning=int(tilt>=.15),
                            ready=int(name!="baseline" and outer and core and tilt<.15 and joint)))
    export("comparison.csv",summary)
    export("jobs.csv",[dict(group=name,**rows(path/"jobs.csv")[0]) for name,path in zip(NAMES,PATHS)])
    print("Sensitivity failures:",sum(not r["within_10pct"] for r in comparison),"/",len(comparison))
    print("Ready:",[r["group"] for r in summary if r["ready"]])


if __name__=="__main__":
    main()

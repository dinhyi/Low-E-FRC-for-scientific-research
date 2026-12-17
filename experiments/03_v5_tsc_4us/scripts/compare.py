"""Small-table comparisons of the two CIC controls and the TSC run."""
from pathlib import Path
import csv,json
import numpy as np

EXP=Path(__file__).resolve().parents[1]
OUT=EXP/"results"
OLD=EXP.parent/"02_v5_peripheral_hyper_resistivity_4us/results"
PATHS=[EXP.parent/"01_v5_baseline_4us/results",OLD/"eta1e-9",OUT/"tsc"]
TIMES=(0,1600,2400,3200,4000)


def rows(f):
    with f.open(encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))


def export(name,data):
    with (OUT/name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def load(path):
    tab={}
    for name in ("grid","shell","returns","checkpoints"):
        for row in rows(path/(name+".csv")):
            t=tab.setdefault(int(row.pop("time_ns")),{})
            t.update({k:float(v) for k,v in row.items() if v})
    job=rows(path/"jobs.csv")[0]["JobID"]
    regions=rows(path/"radial.csv") if path==PATHS[2] else rows(OLD/"radial.csv")
    for ns,t in tab.items():
        if ns not in TIMES: continue
        selection=[r for r in regions if r.get("job",job)==job and int(r["time_ns"])==ns]
        assert len(selection)==6 and sum(int(r["cells"]) for r in selection)==160**3
        for key,other in [("hot","hot"),("low","below")]:
            assert sum(int(r[key]) for r in selection)==t[other]
        r,=[r for r in selection if float(r["r_lo_m"])==.4 and float(r["r_hi_m"])==.5]
        t.update({f"band_{k}":float(r[k]) for k in ("hot","low","Emax_Vm","nmin_m3")})
        layers=[r for r in rows(path/"layers.csv") if int(r["time_ns"])==ns]
        assert len(layers)==4 and sum(int(r["both_10mm"]) for r in layers)==t["both_10mm"]
        for layer in layers:
            t["level"+str(round(float(layer["flux_level"])*100))]=int(layer["both_10mm"])
    return tab


def main():
    checkpoints=[]; summaries=[]; jobs=[]
    for p in PATHS:
        job,=rows(p/"jobs.csv")
        assert job["State"]=="COMPLETED" and job["ExitCode"]=="0:0"
        jobs.append(job)
        t=load(p)
        keys=("band_hot band_low band_Emax_Vm band_nmin_m3 hot below E_max R_Emax min_n R_nmin "
              "E_core_max B_short_rms B4_pct B1_pct B2_pct N4_pct B_raw_pct N_raw_pct B50_pct "
              "N50_pct kinetic_change_pct flux_mWb flux_change_pct elongation tilt_deg ellipse_pct "
              "both_crossed both_10mm both_10mm_pct both_20mm level20 level40 level60 level80 "
              "median_mm p90_mm").split()
        for ns in TIMES:
            checkpoints.append(dict(job=job["JobID"],time_ns=ns,**{k:t[ns][k] for k in keys}))
        ke=np.loadtxt(p/"energy.csv",delimiter=",",skiprows=1)[:,2]
        q=json.loads((p/"summary.json").read_text())
        summaries.append(dict(job=job["JobID"],E_peak=q["E_max_Vm"],E_peak_ns=q["E_peak_ns"],
            B_peak=q["B_max_T"],n_min=q["min_n_m3"],n_min_ns=q["min_n_ns"],
            hot_steps=q["count_over_500k"],low_samples=q["density_samples_below_floor"],
            max_abs_kinetic_pct=100*np.max(abs(ke/ke[0]-1)),
            max_abs_flux_pct=q["max_abs_flux_change_pct"],
            min_both=min(r["both_10mm"] for r in t.values()),
            peak_B4_pct=max(r["B4_pct"] for r in t.values()),
            peak_tilt_deg=max(r["tilt_deg"] for r in t.values())))
    export("checkpoints.csv",checkpoints)
    export("comparison.csv",summaries)
    export("jobs.csv",jobs)
    assert len(checkpoints)==15
    for pair in (summaries,checkpoints[4::5]):
        for item in pair: print(*[round(x,5) if isinstance(x,float) else x for x in item.values()])


if __name__=="__main__":
    main()

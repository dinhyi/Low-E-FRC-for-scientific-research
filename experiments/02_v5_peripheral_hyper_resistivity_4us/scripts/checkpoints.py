import csv,sys
from pathlib import Path
import numpy as np

EXP = Path(__file__).resolve().parents[1]
DATA = EXP/"results"/sys.argv[1]
sys.path.insert(0,str(EXP.parents[1]/"v1"))
from hill import Q


def read(name):
    with (DATA/name).open(encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def save(name,rows):
    with (DATA/name).open("w", encoding="utf8",newline="") as stream:
        writer=csv.DictWriter(stream,list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    lines=read("lines.csv")
    fields=np.vstack([np.loadtxt(DATA/f"extrema_{i}.csv",delimiter=",",skiprows=1) for i in [0,4001]])
    rho=np.loadtxt(DATA/"rho_bounds.csv",delimiter=",",skiprows=1)
    energy=np.loadtxt(DATA/"energy.csv",delimiter=",",skiprows=1)
    layers=[]
    checkpoints=[]
    for row,shell,grid in zip(read("returns.csv"),read("shell.csv"),read("grid.csv"),strict=True):
        ns=int(row["time_ns"])
        assert ns==int(shell["time_ns"])==int(grid["time_ns"])
        group={}
        for line in lines:
            if int(line["time_ns"])!=ns:
                continue
            key=(float(line["flux_level"]),float(line["azimuth_deg"]))
            group.setdefault(key,{})[int(line["direction"])]=line
        assert len(group)==64 and all(set(pair)=={-1,1} for pair in group.values())
        def distances(column):
            return np.array([max(float(x[column] or "inf") for x in pair.values()) for pair in group.values()])
        a,b=distances("distance_mm"), distances("coarse_mm")
        good=a[np.isfinite(a)]
        assert len(good)==int(row["both_crossed"]) and sum(a<=10)==int(row["both_10mm"])
        np.testing.assert_allclose(np.percentile(good,[50,90]),[float(row["median_mm"]),float(row["p90_mm"])])
        for lev in (.2,.4,.6,.8):
            selected=a[[k[0]==lev for k in group]]
            assert len(selected)==16
            returned=selected[np.isfinite(selected)]
            layers.append(dict(time_ns=ns,flux_level=lev,seeds=16,both_crossed=len(returned),
                               both_10mm=sum(selected<=10),both_20mm=sum(selected<=20),
                               median_mm=np.median(returned) if len(returned) else None,
                               p90_mm=np.percentile(returned,90) if len(returned) else None))
        end=2*ns
        np.testing.assert_allclose(fields[end,[5,9]],[float(shell["E_max"]),float(shell["B_max"])],rtol=1.e-8)
        np.testing.assert_allclose(rho[ns//10,3]/Q,float(shell["min_n"]),rtol=1.e-8)
        checkpoints.append(dict(time_ns=ns,peak_to_date_E_Vm=fields[:end+1,5].max(),
                                peak_to_date_B_T=fields[:end+1,9].max(),sampled_min_to_date_m3=rho[:ns//10+1,3].min()/Q,
                                kinetic_change_pct=100*(energy[ns//20,3]/energy[0,3]-1),
                                both_10mm_coarse=sum(b<=10),both_10mm_fine=sum(a<=10),
                                both_10mm_pct=sum(a<=10)*100/64,both_20mm_pct=sum(a<=20)*100/64))
    save("layers.csv",layers)
    save("checkpoints.csv",checkpoints)
    for row in checkpoints:
        print(*row.values())


if __name__=="__main__":
    main()

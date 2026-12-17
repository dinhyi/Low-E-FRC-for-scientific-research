"""Radial localization in cell-centred fields at common times only."""
from pathlib import Path
import sys
import csv
import json
import numpy as np
from fields import ROOT, TRIAL, raw_frame, v4

EXP=Path(__file__).resolve().parents[1]
prev=EXP.parent/"01_v5_baseline_4us"
runs=[prev/"runs/job-1447582"]
for tag in ("eta3e-10","eta1e-9"):
    job=(EXP/(tag+".id")).read_text().strip().split(";")[0]
    runs.append(EXP/("runs/job-"+job))

report=[]
for folder in runs:
    assert json.loads((folder/"execution.json").read_text())["returncode"]==0
    for t in (0,1600,2400,3200,4000):
        a,f=raw_frame(TRIAL,t,folder,("Ex","Ey","Ez","rho"))
        x,y,z=np.ix_(a,a,a)
        r=np.sqrt(x*x+y*y+z*z)
        E=np.sqrt(sum(f["E"+k]**2 for k in "xyz"))
        n=f["rho"]/v4.Q
        edges=[0,.4,.5,.52,.56,.76,1.4]
        for lo,hi in zip(edges,edges[1:]):
            mask=(r>=lo)&(r<hi)
            e=E[mask]
            ni=n[mask]
            report.append(dict(job=folder.name[4:],time_ns=t,r_lo_m=lo,r_hi_m=hi,
                               cells=len(e),Emax_Vm=e.max(),Erms_Vm=np.sqrt(np.mean(e**2)),
                               nmin_m3=ni.min(),hot=int((e>5e5).sum()),low=int((ni<1e20).sum())))
        assert sum(d["cells"] for d in report[-6:])==160**3
        del f
with (EXP/"radial.csv").open("x",newline="") as out:
    w=csv.DictWriter(out,list(report[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(report)
print("radial rows",len(report))

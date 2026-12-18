"""Final frame, two Hill equilibria, identical starts, RK4 step-size check."""
import sys
from pathlib import Path
import numpy as np
import csv
E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/"04_v6a_body_diagonal_tsc_4us/scripts"))
from analysis import raw_frame, TRIAL, NAMES, basis, trace

def rows():
    for name,root in zip(("ref","low"),sys.argv[1:]):
        a,f=raw_frame(TRIAL,4000,Path(root),NAMES[:3])
        for ds in [.004,.002,.001,.0005]:
            pairs={}
            for x in trace(a,[f[k] for k in NAMES[:3]],.4,ds,basis("z")):
                key=(x["flux_level"],x["azimuth_deg"])
                pairs.setdefault(key,{})[x["direction"]]=x["distance_mm"]
            assert len(pairs)==64 and all(set(v)=={-1,1} for v in pairs.values())
            values=np.array([max(v.values()) if None not in v.values() else np.inf for v in pairs.values()])
            yield dict(case=name,step_mm=ds*1000,both_crossed=np.isfinite(values).sum(),
                **{f"within_{t}mm":(values<=t).sum() for t in (5,10,15,20)},
                median_mm=np.median(values),p90_mm=np.percentile(values,90),max_mm=values.max())

if __name__=="__main__":
    rec=list(rows())
    w=csv.DictWriter(sys.stdout,list(rec[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rec)

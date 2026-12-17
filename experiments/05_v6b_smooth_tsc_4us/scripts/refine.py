"""Test whether the late return deficits persist with smaller RK4 steps."""
from analysis import *
import csv
if __name__=='__main__':
    path=Path(sys.argv[1])
    writer=None
    for ns in (3200,4000):
        a,f=raw_frame(TRIAL,ns,path,NAMES[:3])
        for mm in (1.,.5):
            rows=trace(a,[f[k] for k in NAMES[:3]],.4,mm*.001,basis('z'))
            for u in rows:
                row=dict(ns=ns,step_mm=mm,**u)
                if writer is None:
                    writer=csv.DictWriter(sys.stdout,list(row.keys()),lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)

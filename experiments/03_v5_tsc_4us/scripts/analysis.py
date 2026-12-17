"""Run on one CPU in the deployed V5 root after the TSC job completes."""
from pathlib import Path
import sys,csv,json,time
import numpy as np
EXP=Path(__file__).resolve().parents[1]
CONTROL=EXP.parent/"02_v5_peripheral_hyper_resistivity_4us"
sys.path.insert(0,str(CONTROL/"scripts"))
from fields import raw_frame,TRIAL,NAMES,Modes,returns,regional,shell,write,v4

def radial(ns,a,f):
    x,y,z=np.ix_(a,a,a)
    r=np.sqrt(x*x+y*y+z*z)
    E=np.sqrt(sum(f["E"+k]**2 for k in "xyz"))
    n=f["rho"]/v4.Q
    edges=[0,.4,.5,.52,.56,.76,1.4]
    for lo,hi in zip(edges,edges[1:]):
        mask=(r>=lo)&(r<hi)
        e=E[mask]
        ni=n[mask]
        yield dict(time_ns=ns,r_lo_m=lo,r_hi_m=hi,cells=len(e),Emax_Vm=e.max(),
                   Erms_Vm=np.sqrt(np.mean(e**2)),nmin_m3=ni.min(),
                   hot=int((e>5e5).sum()),low=int((ni<1e20).sum()))


def main(folder,out):
    assert (folder/"execution.json").exists()
    assert json.loads((folder/"verified.json").read_text())["passed"]
    out.mkdir()
    tables={k:[] for k in ["grid","shell","returns","lines","regions","radial","field_comparison"]}
    b0=None
    for ns in [0,1600,2400,3200,4000]:
        axis,data=raw_frame(TRIAL,ns,folder,NAMES)
        if not ns: modes=Modes(axis)
        tables["grid"].append(modes.sample(ns,data))
        rec,trans=shell(ns,axis,data,b0)
        if not ns: b0=trans
        tables["shell"].append(rec)
        tables["radial"].extend(radial(ns,axis,data))
        r,traces=returns(ns,axis,data)
        tables["returns"].append(r)
        tables["lines"].extend(traces)
        for job,ref in [("1448411",CONTROL),("1447582",EXP.parent/"01_v5_baseline_4us")]:
            a,f=raw_frame(TRIAL,ns,ref/("runs/job-"+job),NAMES)
            np.testing.assert_array_equal(axis,a)
            tables["regions"].extend(regional(ns,axis,data,f,job))
            for name in NAMES:
                diff=data[name]-f[name]
                tables["field_comparison"].append(dict(time_ns=ns,reference=job,component=name,
                    max_abs=np.max(abs(diff)),relative_l2=np.linalg.norm(diff)/max(1.e-30,np.linalg.norm(f[name]))))
            del f
        print(ns,"both within 10 mm",r["both_10mm"],"p90 mm",r["p90_mm"],flush=True)
        del data
    for name,rows in tables.items(): write(out,name+".csv",rows)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))

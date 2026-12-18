"""Recheck whether broad smoothing masks transfer to higher azimuthal harmonics."""
from pathlib import Path
import csv, sys
import numpy as np
E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/'04_v6a_body_diagonal_tsc_4us/scripts'))
from analysis import Cubic, TRIAL, NAMES, basis, raw_frame, region, smooth, v4

def spectra(run,tag,times):
    spectra0={}
    cut=region(160)
    for ns in times:
        axis,f=raw_frame(TRIAL,ns,run,NAMES[:4])
        v=np.stack([f[k][(cut,)*3] for k in NAMES[:4]])
        del f
        if not ns:
            space=Cubic(axis[cut],rotation=basis("z"))
        for width in (0,25,50):
            data=smooth(v,space.d,width) if width else v
            for lbl,y in (("B",space.magnetic(data[:3])),("N",space.scalar(data[3])[None,...]/v4.Q)):
                key=width,lbl
                if not ns:
                    spectra0[key]=y,space.samples.integral(y)
                z,norm=spectra0[key]
                _,a,_=space.transform(y-z,norm)
                _,ab,_=space.transform(y,norm)
                yield dict(case=tag,time_ns=ns,field=lbl,sigma_mm=width,
                           abs4_pct=ab[4],n4_pct=a[4],high_pct=np.linalg.norm(a[3:]),
                           n3_to_12_pct=np.linalg.norm(a[3:13]),above12_pct=np.linalg.norm(a[13:]),
                           strongest_n=int(np.argmax(a[3:])+3) if ns else None)

if __name__=="__main__":
    tag,job,end=sys.argv[1:]
    assert tag in ("ref","low")
    path=Path(job)
    import json
    cfg=json.loads((path/"parameters.json").read_text())
    assert cfg["model"]["peak"]=={"ref":2e21,"low":5e20}[tag]
    ts=[t for t in [0,1600,2400,3200,4000] if t<=int(end)]
    rows=list(spectra(path,tag,ts))
    out=E/"analysis"/(tag+"_spectrum_"+end+".csv")
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(out.name)
    for row in rows:
        if row["time_ns"]==ts[-1] and row["field"]=="B": print(row)

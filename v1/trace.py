"""Trace instantaneous 3-D magnetic lines for one poloidal circuit, in both directions."""
from pathlib import Path
import argparse
import csv
import json
import numpy as np
from scipy.ndimage import map_coordinates

from hill import Hill
from plotfile import read_plot


def trace(axis, field, a, ds, limit=4.):
    # Start at the inner crossing of four flux levels of the analytic equilibrium.
    flux_fraction, angle, sign = (q.reshape(-1) for q in np.meshgrid(
        [0.2,0.4,0.6,0.8], np.arange(16)*np.pi/8, [-1,1], indexing="ij"))
    radius = a*np.sqrt((1-np.sqrt(1-flux_fraction))/2)
    start = np.column_stack([radius*np.cos(angle), radius*np.sin(angle), np.zeros_like(angle)])
    p = start.copy()
    half = np.zeros(len(p),bool)
    state = np.full(len(p), "length_limit",dtype="U30")
    stop = np.zeros(len(p),bool)
    dist = np.full(len(p),np.nan)
    arc = np.zeros(len(p))
    h = axis[1]-axis[0]
    def direction(point, signs):
        uv = (point.T-axis[0])/h
        b = np.stack([map_coordinates(v,uv,order=1,mode="nearest") for v in field],axis=1)
        strength = np.linalg.norm(b,axis=1)
        return b*(signs/np.maximum(strength,1e-16))[:,None], strength < 1e-9

    for _ in range(int(np.ceil(limit/ds))):
        ids = np.flatnonzero(~stop)
        if not len(ids):
            break
        prev = p[ids]
        s = sign[ids]
        k1,m1 = direction(prev,s)
        k2,m2 = direction(prev+0.5*ds*k1,s)
        k3,m3 = direction(prev+0.5*ds*k2,s)
        k4,m4 = direction(prev+ds*k3,s)
        nxt = prev+ds*(k1+2*k2+2*k3+k4)/6
        p[ids] = nxt
        arc[ids] += ds
        weak = m1 | m2 | m3 | m4
        outside = np.linalg.norm(nxt,axis=1) >= 1.3*a
        for mask,label in [(outside,"radius_limit"),(weak,"magnetic_null")]:
            state[ids[mask]]=label
            stop[ids[mask]]=True
        # A valid circuit must cross the outer and inner halves in order.
        z0,z1 = s*prev[:,2], s*nxt[:,2]
        crossed = ((z0<0)&(z1>=0)) | ((z0>0)&(z1<=0))
        take = np.flatnonzero(crossed & ~stop[ids])
        if not len(take):
            continue
        f = z0[take]/(z0[take]-z1[take])
        mid = prev[take]+f[:,None]*(nxt[take]-prev[take])
        outer = np.linalg.norm(mid[:,:2],axis=1)>a/np.sqrt(2)
        hit = ids[take]
        half[hit[outer & (z0[take]<0)]]=True
        done = (~outer) & (z0[take]>0) & half[hit]
        j = hit[done]
        arc[j] -= (1-f[done])*ds
        dist[j] = np.linalg.norm(mid[done]-start[j],axis=1)
        state[j] = "crossed_inner_plane_again"
        stop[j] = True
    return [dict(flux_level=float(flux_fraction[i]), azimuth_deg=round(np.degrees(angle[i]),4),
                 direction=int(sign[i]), length_m=arc[i], status=state[i],
                 distance_mm=float(1000*dist[i]) if np.isfinite(dist[i]) else None)
            for i in range(len(start))]


def analyze(path):
    cfg=json.loads((path/"parameters.json").read_text())
    a=cfg["model"]["radius"]
    results=[]
    summary=[]
    for step in (0,cfg["steps"]):
        _,t,axes,f=read_plot(path/"fields"/f"step{step:06d}",["Bx","By","Bz"])
        field=[f[k] for k in ("Bx","By","Bz")]
        rough=trace(axes[0],field,a,0.004)
        fine=trace(axes[0],field,a,0.002)
        values=[v["distance_mm"] for v in fine if v["distance_mm"] is not None]
        both=[max(i["distance_mm"],j["distance_mm"]) for i,j in zip(fine[::2],fine[1::2])
              if i["distance_mm"] is not None and j["distance_mm"] is not None]
        delta=[abs(i["distance_mm"]-j["distance_mm"]) for i,j in zip(rough,fine)
               if i["distance_mm"] is not None and j["distance_mm"] is not None]
        results.extend(dict(step=step,**v) for v in fine)
        summary.append(dict(step=step, time_ns=t*1e9, seeds=len(fine)//2,
                     both_crossed=len(both), individual_crossings=len(values),
                     median_worse_direction_mm=float(np.median(both)) if both else None,
                     p90_worse_direction_mm=float(np.percentile(both,90)) if both else None,
                     max_change_halving_step_mm=max(delta,default=None),
                     classification_changes=sum(i["status"]!=j["status"] for i,j in zip(rough,fine))))
    with (path/"lines.csv").open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    (path/"lines.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print(path,summary)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs",nargs="+",type=Path)
    for p in parser.parse_args().runs:
        analyze(p)


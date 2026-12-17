"""Compare two runs in their respective FRC coordinates. Run at deployed V5 root."""
from pathlib import Path
import sys, json
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.integrate import cumulative_trapezoid

EXP=Path(__file__).resolve().parents[1]
P=EXP.parent/"02_v5_peripheral_hyper_resistivity_4us"
sys.path.insert(0,str(P/"scripts"))
from fields import raw_frame, TRIAL, NAMES, write, v4, region
from rotated import basis
from equilibrium import Smooth
from scipy.optimize import brentq
from functools import lru_cache

@lru_cache(None)
def seeds():
    m=Smooth()
    return {f:brentq(lambda r:float(m.normalized_flux(r,0))-f,0.,m.ro) for f in (.2,.4,.6,.8)}

from measure import FieldSpace, smooth

def flux(axis,b,R):
    s=np.linspace(0,1.45*.4,241)
    theta=2*np.pi*np.arange(128)/128
    x,y=s[:,None]*np.cos(theta),s[:,None]*np.sin(theta)
    points=np.stack((x,y,np.zeros_like(x)))
    idx=(np.einsum("ij,j...->i...",R,points)-axis[0])/(axis[1]-axis[0])
    bz=sum(u*map_coordinates(v,idx,order=1) for u,v in zip(R[:,2],b))
    return -2000*np.pi*cumulative_trapezoid(s*bz.mean(1),s,initial=0).min()


class Cubic(FieldSpace):
    def scalar(self,field):
        return map_coordinates(field,self.samples.index,order=3,cval=np.nan)
    def magnetic(self,b):
        x,y,z=np.einsum("ji,j...->i...",self.rotation,np.stack([self.scalar(u) for u in b]))
        c,s=self.samples.cos,self.samples.sin
        return np.stack((x*c+y*s,y*c-x*s,z))

def calibration():
    records=[]
    a=((np.arange(160)+.5)*.01-.8)[region(160)]
    for tag in ('z','body'):
        R=basis('z' if tag=='smooth' else tag)
        for cls in (FieldSpace,Cubic):
          space=cls(a,rotation=R)
          x,y,z=np.ix_(a,a,a)
          u=sum((R[i,0]+1j*R[i,1])*v for i,v in enumerate((x,y,z)))/.4
          for m in (3,4):
              signal=smooth(np.real(u**m)[None,...],space.d,50)[0]
              for label,values in [('B',space.magnetic(R[:,2,None,None,None]*signal)),
                                   ('N',space.scalar(signal)[None,...])]:
                  _,power,_=space.transform(values,space.samples.integral(values))
                  other=np.delete(power,m)
                  records.append(dict(method=cls.__name__,axis=tag,signal=label,n=m,target_pct=power[m],
                      n3_pct=power[3],n4_pct=power[4],largest_other_pct=other.max(),
                      leakage_pct=np.linalg.norm(other)))
    assert max(v["leakage_pct"] for v in records if v["method"]=="Cubic")<.02
    return records

def analyze(folder,tag,out):
    R=basis('z' if tag=='smooth' else tag)
    rows,curves,traces,diagnostics=[],[],[],[]
    part=region(160)
    for ns in [0,1600,2400,3200,4000]:
        axis,f=raw_frame(TRIAL,ns,folder,NAMES)
        B=[f[k] for k in NAMES[:3]]
        phi=flux(axis,B,R)
        if tag=='z':np.testing.assert_allclose(phi,v4.geometry(B[2],axis,.4)['midplane_reversed_flux_mWb'],atol=1e-10)
        data=np.stack([f[k][(part,)*3] for k in NAMES[:4]])
        if ns==0:
            phi0=phi
            initial=data
            spaces=[cls(axis[part],rotation=R) for cls in (FieldSpace,Cubic)]
            baseline={}
        filtered=smooth(data,spaces[0].d,50)
        for sp in spaces:
            for label,field in [('B',sp.magnetic(filtered[:3])),('N',sp.scalar(filtered[3])[None,...])]:
                key=(sp,label)
                if ns==0: baseline[key]=(field,sp.samples.integral(field))
                start,norm=baseline[key]
                _,amp,total=sp.transform(field-start,norm)
                _,absolute,_=sp.transform(field,norm)
                row=dict(axis=tag,time_ns=ns,method=type(sp).__name__,field=label,total_pct=total,
                         **{f'n{i}':amp[i] for i in range(13)},**{f'absolute{i}':absolute[i] for i in range(1,7)})
                assert np.isfinite(list(row.values())[4:]).all()
                rows.append(row)
        sphere=sp.sphere
        E=np.sqrt(sum(f["E"+k]**2 for k in "xyz"))
        n=f["rho"]/v4.Q
        diagnostics.append(dict(axis=tag,time_ns=ns,flux_mWb=phi,loss_pct=100*(1-phi/phi0),
            B_raw_pct=100*np.linalg.norm((data-initial)[:3,sphere])/np.linalg.norm(initial[:3,sphere]),
            Emax_Vm=E.max(),hot=int((E>5e5).sum()),nmin_m3=n.min(),below=int((n<1e20).sum())))
        rec,lines=returns(ns,axis,f,R,tag=="smooth")
        if tag=="smooth":
            check,_=returns(ns,axis,f,R,False)
            rec.update(hill_radii_10=check["both_10mm"],hill_radii_20=check["both_20mm"])
        curves.append(dict(axis=tag,**rec))
        traces.extend(dict(axis=tag,**line) for line in lines)
        print(tag,ns,phi,rec["both_10mm"],flush=True)
        del f,data,B
    for name,items in zip(("modes","returns","lines","diagnostics"),(rows,curves,traces,diagnostics)):
        write(out,tag+"_"+name+".csv",items)

def trace(axis, field, a, ds, R, limit=4., smooth_flux=True):
    # Start at the inner crossing of four flux levels of the analytic equilibrium.
    flux_fraction, angle, sign = (q.reshape(-1) for q in np.meshgrid(
        [0.2,0.4,0.6,0.8], np.arange(16)*np.pi/8, [-1,1], indexing="ij"))
    radius = a*np.sqrt((1-np.sqrt(1-flux_fraction))/2)
    if smooth_flux:radius=np.array([seeds()[u] for u in flux_fraction])
    start = np.column_stack([radius*np.cos(angle), radius*np.sin(angle), np.zeros_like(angle)])
    p = start.copy()
    half = np.zeros(len(p),bool)
    state = np.full(len(p), "length_limit",dtype="U30")
    stop = np.zeros(len(p),bool)
    dist = np.full(len(p),np.nan)
    arc = np.zeros(len(p))
    h = axis[1]-axis[0]
    def direction(point, signs):
        uv = ((point@R.T).T-axis[0])/h
        b = np.stack([map_coordinates(v,uv,order=1,mode="nearest") for v in field],axis=1)@R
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


def returns(ns, axis, fields,R,smooth_flux=True):
    b = [fields[k] for k in NAMES[:3]]
    coarse = trace(axis,b,.40,.004,R,smooth_flux=smooth_flux)
    fine = trace(axis,b,.40,.002,R,smooth_flux=smooth_flux)
    assert len(fine)==len(coarse)==128
    pairs, deltas = [], []
    changes = 0
    # Pair on flux surface and launch angle; never assume a meshgrid sign order.
    def key(row):
        return row["flux_level"], row["azimuth_deg"], -row["direction"]
    for table in (fine, coarse):
        table.sort(key=key)
        assert len(set(map(key, table))) == 128
    assert list(map(key, fine)) == list(map(key, coarse))
    for index in range(0,128,2):
        f, r = fine[index:index+2]
        assert f["direction"]==1 and r["direction"]==-1
        assert f["azimuth_deg"]==r["azimuth_deg"] and f["flux_level"]==r["flux_level"]
        for a,c in zip(fine[index:index+2],coarse[index:index+2]):
            changes += int(a["status"] != c["status"])
            if None not in (a["distance_mm"],c["distance_mm"]):
                deltas.append(abs(a["distance_mm"]-c["distance_mm"]))
        if None not in (f["distance_mm"],r["distance_mm"]):
            pairs.append(max(f["distance_mm"],r["distance_mm"]))
    rec = dict(time_ns=ns, seeds=64, both_crossed=len(pairs),
               both_10mm=sum(d<=10 for d in pairs), both_20mm=sum(d<=20 for d in pairs),
               median_mm=np.median(pairs) if pairs else None,
               p90_mm=np.percentile(pairs,90) if pairs else None,
               max_delta_mm=max(deltas,default=None), classification_changes=changes)
    for sign,key in [(1,"forward"),(-1,"reverse")]:
        dist = [v["distance_mm"] for v in fine if v["direction"]==sign and v["distance_mm"] is not None]
        rec[key+"_crossed"] = len(dist)
        rec[key+"_10mm"] = sum(d<=10 for d in dist)
        rec[key+"_median_mm"] = np.median(dist) if dist else None
        rec[key+"_p90_mm"] = np.percentile(dist,90) if dist else None
    return rec,[dict(time_ns=ns,**f,coarse_mm=c["distance_mm"],coarse_status=c["status"]) for f,c in zip(fine,coarse)]



if __name__=="__main__":
    out=Path(sys.argv[2])
    out.mkdir(exist_ok=True)
    if sys.argv[1]=='test':
        records=calibration()
        write(out,"calibration.csv",records)
        print("Maximum cubic cross-talk (%)",max(x['leakage_pct'] for x in records if x['method']=='Cubic'))
    else:
        tag=sys.argv[1]
        assert tag in ('body','z','smooth')
        analyze(Path(sys.argv[3]),tag,out)

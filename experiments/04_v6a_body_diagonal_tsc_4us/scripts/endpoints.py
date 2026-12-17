from pathlib import Path
import numpy as np, sys
from analysis import *
def trace_end(axis, field, a, ds, R, phase, limit=4.):
    # Start at the inner crossing of four flux levels of the analytic equilibrium.
    flux_fraction, angle, sign = (q.reshape(-1) for q in np.meshgrid(
        [0.2,0.4,0.6,0.8], np.arange(16)*np.pi/8+np.deg2rad(phase), [-1,1], indexing="ij"))
    radius = a*np.sqrt((1-np.sqrt(1-flux_fraction))/2)
    start = np.column_stack([radius*np.cos(angle), radius*np.sin(angle), np.zeros_like(angle)])
    p = start.copy()
    half = np.zeros(len(p),bool)
    state = np.full(len(p), "length_limit",dtype="U30")
    stop = np.zeros(len(p),bool)
    dist = np.full(len(p),np.nan)
    arc = np.zeros(len(p))
    end=np.full_like(p,np.nan)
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
        end[j]=mid[done]
        dist[j] = np.linalg.norm(mid[done]-start[j],axis=1)
        state[j] = "crossed_inner_plane_again"
        stop[j] = True
    rr=np.hypot(end[:,0],end[:,1])
    dr=(rr-radius)*1000
    tangent=2000*np.sqrt(radius*rr)*np.sin((np.arctan2(end[:,1],end[:,0])-angle)/2)
    np.testing.assert_allclose(np.hypot(dr,tangent),dist*1000,atol=1e-10)
    return [dict(dr_mm=dr[i],azimuthal_chord_mm=abs(tangent[i]),flux_level=float(flux_fraction[i]), azimuth_deg=round(np.degrees(angle[i]),4),
                 direction=int(sign[i]), length_m=arc[i], status=state[i],
                 distance_mm=float(1000*dist[i]) if np.isfinite(dist[i]) else None)
            for i in range(len(start))]



if __name__=='__main__':
    out=EXP/'analysis'
    rows=[]
    for tag,run in zip(('z','body'),sys.argv[1:]):
        R=basis(tag)
        axis,f=raw_frame(TRIAL,4000,Path(run),NAMES[:3])
        for phase in [0.,11.25]:
            results=trace_end(axis,[f[k] for k in NAMES[:3]],.40,.002,R,phase)
            for row in results:rows.append(dict(axis=tag,offset_deg=phase,**row))
    write(out,'endpoints.csv',rows)

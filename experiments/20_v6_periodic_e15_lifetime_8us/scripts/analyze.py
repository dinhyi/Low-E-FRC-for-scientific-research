"""Experiment 20, same field and flux conventions as experiment 19."""
from shape20 import fieldstats
import numpy as np,sys,json,csv
from pathlib import Path
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base.parent/'05_v6b_smooth_tsc_4us/scripts'))
import analysis as old
from plotfile import read_plot
from scipy.constants import elementary_charge as q
from types import SimpleNamespace
out=base/'compare';out.mkdir(exist_ok=True)
def write(name,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def flux(b,axis):
    r=np.linspace(0,.46,241);th=np.arange(128)*np.pi/64
    x=r[:,None]*np.cos(th);y=r[:,None]*np.sin(th)
    u=[(v-a[0])/.01 for v,a in zip([x,y,x*0],axis)]
    val=map_coordinates(b,u,order=1)
    return -2e3*np.pi*cumulative_trapezoid(val.mean(1)*r,r,initial=0).min()
def axes(n,ax,pec):
    # Choose the density axis closest to the design z axis initially, then
    # follow its principal moment rank. The eigenvalue gap diagnoses degeneracy.
    x,y,z=np.ix_(*ax)
    sel=x*x+y*y+(z/(1.5 if pec else 1))**2 < .44**2
    pos=np.stack([u[sel] for u in np.broadcast_arrays(x,y,z)])
    w=n[sel]-2e20
    pos-=(pos@w/w.sum())[:,None]
    cov=(pos*w)@pos.T/w.sum()
    vals,v=np.linalg.eigh(cov)
    rank=2 if pec else 0
    return dict(major_tilt_deg=np.degrees(np.arccos(np.clip(abs(v[2,rank]),0,1))),
        major_gap=abs(vals[rank]-vals[1]),xx=cov[0,0],yy=cov[1,1],zz=cov[2,2],
        odd_n1=2*np.hypot(cov[0,2],cov[1,2])/np.trace(cov))
def valid_count():
    u=abs(np.arange(128)-63.5)*.01+.005
    return int((np.hypot(u[:,None],u)<.521894377364455).sum())*160
def study(case,path):
    ref=base.parent/'19_v6_periodic_e15_tsc_4us/job-1479080/8000/fields'
    extra=[]
    names=['Bx','By','Bz','rho','Ex','Ey','Ez','T_proton','divB']
    pec=True
    levels=[.2,.4,.6,.8]
    radii={f:.4*np.sqrt((1-np.sqrt(1-f))/2) for f in levels}
    old.seeds=lambda:radii
    assert valid_count()==1335040
    start={};hist=[];modes=[];traces=[];refine=[];axis=(np.arange(128)-63.5)*.01
    sp=old.Cubic(axis,rotation=np.eye(3))
    xy=np.hypot(abs(axis[:,None])+.005,abs(axis[None,:])+.005)
    valid=(xy<.521894377364455)[:,:,None]
    for k in [0,3200,4800,6400,8000,10000,12000,14000,16000]:
        here=ref if k<8000 else path
        step,t,ax,f=read_plot(here/('step%06d'%k),names)
        assert abs(t-k*5e-10)<1e-15 and all(np.isfinite(v).all() for v in f.values())
        extra.append(fieldstats(ax,f,k))
        if k==8000:
            _,tt,axes0,f0=read_plot(ref/'step008000',names)
            assert all(np.array_equal(x,y) for x,y in zip(axes0,ax)) and tt==t
            rows=[]
            for key in names:
                err=f[key]-f0[key]
                rows.append(dict(field=key,max_abs=abs(err).max(),relative_L2=np.linalg.norm(err)/max(np.linalg.norm(f0[key]),1e-30),rms=np.sqrt(np.mean(err**2))))
            write('overlap3d',rows)
            del f0,err
        assert step==k
        crop=tuple(slice((len(v)-128)//2,(len(v)+128)//2) for v in ax)
        data=np.stack([f[l][crop] for l in ['Bx','By','Bz','rho']])
        n=f['rho']/q;data[3]/=q
        phi=flux(f['Bz'],ax)
        if not step:phi0=phi
        for mm in (0,25,50):
            # Same physical mask for both cases, no samples from material/outside.
            if mm:
                den=gaussian_filter(valid.astype(float),(mm/10,mm/10,0),mode='constant')
                h=gaussian_filter(data*valid,(0,mm/10,mm/10,mm/10),mode='nearest')/np.maximum(den,1e-12)
            else:h=data*valid
            for label,val in [('B',sp.magnetic(h[:3])),('N',sp.scalar(h[3])[None])]:
                if not k:start[label,mm]=val,sp.samples.integral(val)
                init,norm=start[label,mm]
                _,delta,_=sp.transform(val-init,norm)
                _,power,_=sp.transform(val,norm)
                modes.append(dict(case=case,ns=k/2,sigma=mm,field=label,**{'n'+str(j):delta[j] for j in range(1,7)},
                    high=np.linalg.norm(delta[3:]),**{'abs'+str(j):power[j] for j in range(1,7)}))
        # Native rectangular spacing. Inner/outer plane crossings as experiment 05.
        for ds in ([4,2,1,.5] if k>=8000 else [4,2,1]):
            lines=trace(ax,[f[l] for l in ['Bx','By','Bz']],.4,ds*.001,np.eye(3),pec=pec)
            vals=np.array([l['distance_mm'] if l['distance_mm']!=None else np.inf for l in lines]).reshape(-1,2).max(1)
            good=vals[np.isfinite(vals)]
            rec=dict(case=case,ns=k/2,ds=ds,complete=len(good),both10=int((vals<=10).sum()),both15=int((vals<=15).sum()),both20=int((vals<=20).sum()),
                median=np.median(good) if len(good) else np.nan,p90=np.percentile(good,90) if len(good) else np.nan)
            refine.append(rec)
            if ds==2:
                traces.extend(dict(case=case,ns=k/2,**v) for v in lines)
                hist.append(dict(**rec,**axes(n,ax,True),flux=phi,retain=100*phi/phi0))
        print(case,k,phi,flush=True)
    write('shape',extra)
    for tag,rows in [('hist',hist),('modes',modes),('lines',traces),('refine',refine)]:write(case+'_'+tag,rows)
def trace(axis, field, a, ds, R, limit=4., smooth_flux=True,pec=False):
    # Start at the inner crossing of four flux levels of the analytic equilibrium.
    flux_fraction, angle, sign = (q.reshape(-1) for q in np.meshgrid(
        [0.2,0.4,0.6,0.8], np.arange(16)*np.pi/8, [-1,1], indexing="ij"))
    radius = a*np.sqrt((1-np.sqrt(1-flux_fraction))/2)
    if smooth_flux:radius=np.array([old.seeds()[u] for u in flux_fraction])
    start = np.column_stack([radius*np.cos(angle), radius*np.sin(angle), np.zeros_like(angle)])
    p = start.copy()
    half = np.zeros(len(p),bool)
    state = np.full(len(p), "length_limit",dtype="U30")
    stop = np.zeros(len(p),bool)
    dist = np.full(len(p),np.nan)
    arc = np.zeros(len(p))
    h=.01
    def direction(point, signs):
        uv = ((point@R.T).T-np.array([v[0] for v in axis])[:,None])/h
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
        outside = (np.linalg.norm(nxt/[1,1,1.5],axis=1)>=1.3*a) if pec else np.linalg.norm(nxt,axis=1) >= 1.3*a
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



if __name__=='__main__':study('Life',base/('job-'+sys.argv[1])/'fields')

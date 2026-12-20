import runpy
from pathlib import Path
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name('compare.py'))).items() if not k.startswith('_')})
def trace(axis, field, a, ds, R, limit=4., smooth_flux=True,pec=False):
    # Start at the inner crossing of four flux levels of the analytic equilibrium.
    flux_fraction,angle,sign=targets.T
    angle=angle*np.pi/180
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
    field=[np.pad(a,((0,0),(0,0),(1,1)),mode='wrap') for a in field]
    def direction(point, signs):
        uv = ((point@R.T).T-np.array([v[0] for v in axis])[:,None])/h
        uv[2]=uv[2]%160+1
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
        outside = ((np.linalg.norm(nxt[:,:2],axis=1)>=.460)|(abs(nxt[:,2])>=.795)) if pec else np.linalg.norm(nxt,axis=1) >= 1.3*a
        for mask,label in [(np.linalg.norm(nxt[:,:2],axis=1)>=.460,"cylinder"),(weak,"magnetic_null")]:
            state[ids[mask]]=label
            stop[ids[mask]]=True
        # A valid circuit must cross the outer and inner halves in order.
        plane=1.6*np.round(prev[:,2]/1.6)
        z0,z1 = s*(prev[:,2]-plane),s*(nxt[:,2]-plane)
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
        mid[:,2]-=plane[take]
        dist[j] = np.linalg.norm(mid[done]-start[j],axis=1)
        state[j] = "crossed_inner_plane_again"
        stop[j] = True
    return [dict(flux_level=float(flux_fraction[i]), azimuth_deg=round(np.degrees(angle[i]),4),
                 end_r_m=np.linalg.norm(p[i,:2]),end_z_m=p[i,2],direction=int(sign[i]), length_m=arc[i], status=state[i],
                 distance_mm=float(1000*dist[i]) if np.isfinite(dist[i]) else None)
            for i in range(len(start))]




g=np.load(base/'scripts/periodic.npz')
curve=CubicSpline(g['r_m'],-g['psi_Wb_per_rad'][:,0]/(.09779322260224306/(2*np.pi)))
old.seeds=lambda:{u:brentq(lambda r:curve(r)-u,0,.283) for u in [.2,.4,.6,.8]}
with (out/'Near_lines.csv').open() as f:
 targets=np.array([[float(a[i]) for i in ['flux_level','azimuth_deg','direction']] for a in csv.DictReader(f) if float(a['ns'])==4000 and a['status']=='axial'])
if not len(targets):print('No axial crossings to revisit');sys.exit(0)
_,_,ax,f=read_plot(base/('job-'+sys.argv[1])/'fields'/'step008000',['Bx','By','Bz'])
rows=[]
for ds in [4,2,1,.5]:
 for v in trace(ax,[f[l] for l in ['Bx','By','Bz']],.4,ds*.001,np.eye(3),pec=True):
    rows.append(dict(ds_mm=ds,**v))
write('periodic_endpoints',rows)

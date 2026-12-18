from geometry10 import *
import hashlib
peaks=[];surfs=[];legs=[];archives={};checks=[]
prev=pd.read_csv(E9/'results/modes.csv')
def evaluate(tag,pack,n,t,w):
    label=f'n{n}_t{t}_w{w}'
    meta=dict(case=tag,n=n,ns=t,sigma=w)
    model,ro,u,dm,fr=eq(tag)
    sample=components(pack[label].astype(complex),pack['r'],pack['z'])
    # Cross-check using precisely 09's sphere quadrature.
    z=(np.arange(64)[:,None]-31.5)*.0125
    r=np.sqrt(.16-z*z)*(np.arange(32)+.5)/32
    dr=r[:,1:2]-r[:,0:1]
    val=sample(np.maximum(.005,r),np.broadcast_to(z,r.shape))
    key=prev[(prev.case==tag)&(prev.time_ns==t)&(prev.sigma_mm==w)]
    for field,power in [('B',np.sum(abs(val[:3])**2,axis=0)),('N',abs(val[3])**2)]:
        row=key[key.field==field].iloc[0]
        # use t=0 RMS of B or n from an independent table if available;
        # cross-check parity and rms radius directly using the dimensional coefficients.
        if field=='B':
            rms=np.sqrt((power*r**3*dr).sum()/(power*r*dr).sum())
            sym=(val[:3]+val[:3,::-1]*np.array([-1,-1,1])[:,None,None])/2
            parity=100*(abs(sym)**2*r*dr).sum()/(power*r*dr).sum()
            if n==4:checks.append(dict(**meta,rms_r_m=rms,reference_r_m=row.rms_radius_m,parity=parity,reference_parity=row.midplane_pct))
    # Integrate r dr dz over equilibrium closed volume. O-ring has zero measure.
    r,z=np.meshgrid(np.arange(.005,.422,.005),np.arange(-.4175,.42,.005))

    U=u(r,z)
    f,b=project(sample(r,z),fr,r,z)
    closed=U>0
    pw=sum(abs(f[k])**2 for k in ('Bpsi','Bpar','Bphi'))
    weight=pw*r*closed
    weak=b<.02
    res=dict(**meta,**frac(f,r*closed),**{'strong_'+k:v for k,v in frac(f,r*closed*~weak).items()},
        R_O=ro,D_min_u=dm,weak_energy=(weight*weak).sum()/weight.sum(),
        edge_energy=(weight*(U<.2)).sum()/weight.sum(),ring_energy=(weight*(U>.8)).sum()/weight.sum(),
        near_D_energy=(weight*(abs(U-dm)<.1)).sum()/weight.sum(),
        within_5cm_ring=(weight*(np.hypot(r-ro,z)<.05)).sum()/weight.sum(),
        outer_branch=(weight*(r>ro)).sum()/weight.sum())
    for k,q in [('B',np.sqrt(pw)),('N',abs(f['dn'])),('bend',abs(f['Bpsi'])),('Bpar',abs(f['Bpar']))]:
        i=np.unravel_index(np.argmax(q*closed),q.shape)
        res.update({k+'_r':r[i],k+'_z':z[i],k+'_u':U[i],k+'_amp':q[i],k+'_distance_O':np.hypot(r[i]-ro,z[i]),k+'_B0':b[i]})
    peaks.append(res)
    levels=[('u20',.2),('u40',.4),('u60',.6),('u80',.8),('Bpeak',res['B_u']),('Npeak',res['N_u']),('Dmin',dm)]
    profiles=[]
    for lbl,level in levels:
        x,y,dl=line(tag,float(level))
        vec,b0=project(sample(x,y),fr,x,y)
        vals=dict(**meta,surface=lbl,u=level)
        theta=np.arange(256)*2*np.pi/256
        q=vec['X']
        wt=dl/b0
        rec=dict(**vals,**frac(vec,dl),**{'tube_'+k:v for k,v in frac(vec,wt).items()},
                 B0_min=b0.min(),circulation_m=dl.sum(),r_in=x[128],r_out=x[0],
                 X_constant=coherence(q,wt),X_constant_dl=coherence(q,dl),
                 X_even=(abs((q+q[(-np.arange(256))%256])/2)**2*wt).sum()/(abs(q)**2*wt).sum(),
                 N_constant=coherence(vec['dn'],wt),
                 X_cos=abs((q*np.cos(theta)*wt).sum())**2/((abs(q)**2*wt).sum()*(np.cos(theta)**2*wt).sum()),
                 X_sin=abs((q*np.sin(theta)*wt).sum())**2/((abs(q)**2*wt).sum()*(np.sin(theta)**2*wt).sum()))
        surfs.append(rec)
        for field,arr in vec.items():
            a,c=arr[128],arr[0]
            scale=np.nanmax(abs(arr)) if np.isfinite(arr).any() else np.nan
            legs.append(dict(**vals,field=field,inner=abs(a),outer=abs(c),ratio=abs(a)/abs(c) if abs(c)>0 else np.nan,
                phase_deg=np.angle(a*c.conjugate(),deg=True),min_leg_vs_peak=min(abs(a),abs(c))/scale,
                resolved=bool(np.isfinite(a+c) and min(abs(a),abs(c))>=.1*scale)))
        profiles.append(np.array([x,y,b0,dl,*vec.values()]))
    archives[tag+'_'+label]=np.array(profiles,dtype=np.complex64)
    archives['keys']=np.array(['r','z','B0','dl',*vec.keys()])
    archives['labels']=np.array([l for l,v in levels])
if __name__=='__main__':
    for row in pd.read_csv(D/'transfer.csv').itertuples():
        assert hashlib.sha256((D/row.file).read_bytes()).hexdigest()==row.sha256
    for tag in cases:
        with np.load(D/(tag+'.npz'),allow_pickle=False) as pack:
            for t in (2400,3200,4000):
                for n in ([4,2] if tag=='A18' and t>2400 else [4]):
                    for w in [50,25,0]:evaluate(tag,pack,n,t,w)
    for name,rows in [('peaks',peaks),('surfaces',surfs),('legs',legs),('crosscheck',checks)]:
        pd.DataFrame(rows).to_csv(D/(name+'.csv'),index=False,float_format='%.10g')
    np.savez_compressed(D/'contours.npz',**archives)
    p=pd.DataFrame(peaks);c=pd.DataFrame(checks)
    assert np.allclose(p.fpsi+p.fpar+p.fphi,1)
    print(c.assign(mm=1000*abs(c.rms_r_m-c.reference_r_m),pp=abs(c.parity-c.reference_parity)).groupby('sigma')[['mm','pp']].max())
    print(p[p.sigma==50][['case','n','ns','fpsi','fpar','fphi','B_r','B_z','B_u','N_u','ring_energy','edge_energy','outer_branch']].round(4).to_string(index=False))

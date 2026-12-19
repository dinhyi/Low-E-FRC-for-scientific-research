"""Reduce native Yee snapshots in V5 root. No writes to reference experiments."""
from load14 import *
import csv
from scipy.ndimage import map_coordinates
sys.path.insert(0,str(here.parents[1]/'05_v6b_smooth_tsc_4us/scripts'))
from analysis import Cubic,smooth
from plotfile import read_plot
job=Path(sys.argv[1]);out=job/'summary';out.mkdir(exist_ok=True)
def write(k,rows):
    with (out/(k+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def native(step):
    a=np.empty((6,*N));mask=np.empty_like(a,dtype=np.int32);n=np.zeros(N);covered=np.zeros(N,bool)
    for f in sorted((job/'10').glob(f'native_{step}_*.bin')):
        with f.open('rb') as h:
            dim=np.fromfile(h,'<i4',6);u,v,w=dim[3:]
            sl=tuple(slice(i,i+j) for i,j in zip(dim[:3],dim[3:]))
            assert not covered[sl].any()
            covered[sl]=True
            for arr in [a,mask]:
                arr[(slice(None),)+sl]=np.fromfile(h,arr.dtype,6*u*v*w).reshape(6,w,v,u).transpose(0,3,2,1)
            if step:n[sl]=np.fromfile(h,'<f8',u*v*w).reshape(w,v,u).T/qe
            assert not h.read(1)
    assert covered.all() and np.isfinite(a).all()
    return a[:3],a[3:],mask,n
def avg(v,i,delta=-1):return .5*(v+np.roll(v,delta,i))
def center(v):return avg(avg(avg(v,0),1),2)
def read(k,step):
    frame=next(p for p in (job/str(k)/'fields').glob('step*') if int(p.name[4:])==step)
    j,t,ax,d=read_plot(frame,['rho'])
    assert j==step
    return d['rho']/qe
def flux(b):
    rr=np.linspace(0,.46,241)
    th=np.arange(128)*np.pi/64
    X=rr[:,None]*np.cos(th);Y=rr[:,None]*np.sin(th)
    from scipy.integrate import cumulative_trapezoid
    v=map_coordinates(b,[X/dx+63.5,Y/dx+63.5,X*0+79.5],order=1)
    return -2e3*np.pi*cumulative_trapezoid(v.mean(axis=1)*rr,rr,initial=0).min()
def force(B,n):
    J=[];bn=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        J.append(avg((B[k]-np.roll(B[k],1,j)-B[j]+np.roll(B[j],1,k))/(mu_0*dx),i,1))
        bn.append(avg(avg(B[i],j,1),k,1))
    F=[];P=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        F.append(avg(J[j]*bn[k]-J[k]*bn[j],i))
        P.append(900*qe*(roll(n,i)-n)/dx)
    return np.array(F),np.array(P)
def main():
    meta=json.loads((job/'stats.json').read_text())
    target=np.load(job/'target.npy')
    raw=np.load(job/'raw.npy')
    meas=read(0,0);repeated=read(10,0)
    print('repeated density delta / bg',abs(meas-repeated).max()/bg)
    initial={};rows=[];modes=[];radial=[];balance=[];rings=[];circles=[]
    axis=x+.005;R=np.hypot(axis[:,None],axis[None,:])
    Rn=np.hypot(x[:,None],x[None,:])
    sp=Cubic(axis,rotation=np.eye(3))
    for step in [0,10]:
        B,E,flags,n=native(step)
        if not step:
            B0=B.copy();n=target
        else:meas=read(10,step)
        assert np.all(flags==flags[:,:,:,0:1])
        reg=flags[2,:,:,0].astype(bool)
        active=flags[5,:,:,0].astype(bool)
        layer=reg&(R>rw-.02);rim=(R<rw)&(R>=rw-.01)
        et=[];db=[];bn0=[];faces=0
        for i in range(2):
            other=1-i
            face=reg^np.roll(reg,1,i)
            faces+=face.sum()
            for j,sel in [(other,face),(2,face|np.roll(face,1,other))]:
                assert not flags[3+j][sel].any(), (i,j,'unmasked wall edge')
                et.append(abs(E[j][sel]).max())
            db.append(abs(B[i][face]-B0[i][face]).max())
            bn0.append(abs(B0[i][face]).max())
        b=np.array([avg(v,i) for i,v in enumerate(B)])
        ec=np.array([avg(avg(v,(i+1)%3),(i+2)%3) for i,v in enumerate(E)])
        en=np.linalg.norm(ec,axis=0)
        idx=np.unravel_index(np.argmax(en*reg[:,:,None]),N)
        node=active&(Rn>rw-.025)
        div=sum((roll(B[i],i)-B[i])/dx for i in range(3))
        # Interpolate from regular-side cell centers 20 mm inboard; distinct from discrete PEC.
        th=np.arange(720)*np.pi/360
        u,v=np.cos(th)[:,None],np.sin(th)[:,None]
        loc=np.broadcast_arrays(63.5+(rw-.02)*u/dx,63.5+(rw-.02)*v/dx,np.arange(160)[None,:])
        samp=lambda q:map_coordinates(q,loc,order=1)
        et2=np.hypot(u*samp(ec[1])-v*samp(ec[0]),samp(ec[2]))
        dr=u*samp(avg(B[0]-B0[0],0))+v*samp(avg(B[1]-B0[1],1))
        for depth in [0,.005,.01,.02,.03]:
            loc=np.broadcast_arrays(63.5+(rw-depth)*u/dx,63.5+(rw-depth)*v/dx,np.arange(160)[None,:])
            # True stagger interpolation rather than cell-centered for the ideal circular surface
            def project(field,i,edge):
                offsets=np.ones(3)*.5 if edge else np.zeros(3)
                offsets[i]=.5-offsets[i]
                return map_coordinates(field[i],[loc[j]+offsets[j] for j in range(3)],order=1,mode='grid-wrap')
            etphi=u*project(E,1,1)-v*project(E,0,1)
            tang=np.hypot(etphi,project(E,2,1))
            normal=u*project(B-B0,0,0)+v*project(B-B0,1,0)
            circles.append(dict(step=step,depth_mm=depth*1e3,Et_Vm=tang.max(),Et_rms=np.sqrt(np.mean(tang**2)),dBn_T=abs(normal).max(),dBn_rms=np.sqrt(np.mean(normal**2))))
        for label,sel in [('regular',reg),('last_regular',layer),('center_inside',R<rw),('last_10mm',rim),('cut_inside',(R<rw)&~reg)]:
            idx2=np.unravel_index(np.argmax(en*sel[:,:,None]),N)
            den=meas[sel]
            rings.append(dict(step=step,selection=label,cells=den.size,n_min=den.min(),n_avg=den.mean(),below=int((den<1.e20).sum()),Emax=en[sel].max(),r_peak=R[idx2[:2]],z_peak=z[idx2[2]]+.005))
        counts=np.loadtxt(job/'10/diags/reducedfiles/count.txt',ndmin=2)
        cnt=counts[counts[:,0]==step][0]
        rows.append(dict(step=step,faces=int(faces),regular_cells=int(reg.sum()*160),Et_max=max(et),dBn_max=max(db),
           abs_Bn0_max=max(bn0),Et_20mm=et2.max(),dBr_20mm=abs(dr).max(),divB_max=abs(div[reg]).max(),
           nmin_regular=meas[reg].min(),under_regular=int((meas[reg]<1e20).sum()),
           nmin_layer=meas[layer].min(),nmin_geometric_rim=meas[rim].min(),under_geometric_rim=int((meas[rim]<1e20).sum()),
           node_min=n[node].min(),node_under=int((n[active]<1e20).sum()),node_source='native' if step else 'forward TSC',
           raw_node_min=raw[node].min(),deposit_diff=abs(meas[reg]-center(n)[reg]).max()/bg,
           Bmax_all=np.linalg.norm(b,axis=0).max(),Bmax_fluid=np.linalg.norm(b,axis=0)[reg].max(),Emax=en[reg].max(),Ewall=en[layer].max(),E_r=R[idx[:2]],E_x=axis[idx[0]],E_y=axis[idx[1]],E_z=z[idx[2]]+.005,
           flux_mWb=flux(b[2]),count=int(cnt[2]),count_change=cnt[2]/meta['count']-1,weight=cnt[4],weight_change=cnt[4]/meta['weight']-1))
        print(rows[-1],flush=True)
        for j in range(53):
            mask=reg&(R>=j*.01)&(R<(j+1)*.01)
            if mask.any():radial.append(dict(step=step,r_mm=j*10+5,nmin=meas[mask].min(),nmean=meas[mask].mean(),Emax=en[mask].max(),Emean=en[mask].mean()))
        if step==0:
            F,P=force(B,n)
            for tag,sel in [('core',Rn<=.40),('interior',Rn<=.37),('rim',node)]:
                diff=(F-P)[:,sel,:]
                norm=np.linalg.norm(P[:,Rn<=.40,:])
                balance.append(dict(zone=tag,residual_L2_over_core_gradp=np.linalg.norm(diff)/norm,peak_N_m3=abs(diff).max()))
            rho2=Rn[:,:,None]**2+z[None,None,:]**2
            for name,mask3 in [('sphere',rho2<=.4**2),('deep_closed',n>bg*2),('closed',n>bg*1.0001)]:
                a1=F[:,mask3];a2=P[:,mask3]
                balance.append(dict(zone=name,residual_L2_over_core_gradp=np.linalg.norm(a1-a2)/np.linalg.norm(a2),peak_N_m3=abs(a1-a2).max()))
        dat=np.concatenate([b,meas[None]])[:,:,:,16:144]
        for sig in [0,50]:
            g=smooth(dat,dx,sig) if sig else dat
            for key,data in [('B',sp.magnetic(g[:3])),('density',sp.scalar(g[3])[None,...])]:
                if not step:initial[sig,key]=(data,sp.samples.integral(data))
                v0,norm=initial[sig,key]
                _,aa,_=sp.transform(data,norm)
                _,dd,_=sp.transform(data-v0,norm)
                modes.append(dict(step=step,sigma_mm=sig,field=key,n4_abs_pct=aa[4],n4_delta_pct=dd[4]))
    for name,tab in [('metrics',rows),('profiles',radial),('modes',modes),('force',balance),('rings',rings),('circle',circles)]:write(name,tab)
if __name__=='__main__':main()

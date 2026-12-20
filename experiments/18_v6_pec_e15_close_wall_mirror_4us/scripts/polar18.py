"""Spatial interpretation only. Evaluate regular cells, never infer native EB BC from a cut cell."""
from pathlib import Path
import runpy
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name('compare.py'))).items() if not k.startswith('_')})
from scipy.interpolate import RectBivariateSpline
g=np.load(base/'scripts/periodic.npz')
def interp(k):
    a=RectBivariateSpline(g['r_m'],g['z_m'],g[k])
    return lambda r,z:a.ev(r,np.abs(z))*(np.sign(z) if k=='Br_T' else 1)
psi=interp('psi_Wb_per_rad')
u=lambda r,z:-psi(r,z)*2*np.pi/.09779322260224306
ro=g['r_m'][g['psi_Wb_per_rad'][:,0].argmin()]
z,r=np.meshgrid((np.arange(124)-61.5)*.01,np.arange(.005,.42001,.005),indexing='ij')
rad=interp('Br_T')(r,z);axial=interp('Bz_T')(r,z)
b=np.hypot(rad,axial);br=rad/b;bz=axial/b
U=u(r,z);mask=(U>0)
angle=np.arange(128)*np.pi/64
c,h=np.cos(angle),np.sin(angle)
ind=np.stack([r[0,:,None]*v/.01+63.5 for v in (c,h)])
x=(np.arange(128)-63.5)*.01
xy=np.hypot(abs(x[:,None])+.005,abs(x[None,:])+.005)
R=np.hypot(x[:,None],x[None,:]);reg=np.loadtxt(base/('job-'+sys.argv[1])/'active.csv',delimiter=',').astype(bool)
near=reg&(R>.440)
def projected(d,mm):
    den=gaussian_filter(reg.astype(float),mm/10,mode='constant') if mm else 1
    def sample(v):
        f=d[v]*reg[:,:,None]
        if mm:
            f=gaussian_filter(f,mm/10,mode=['constant','constant','wrap'])/np.maximum(den[:,:,None],1e-16)
        return np.stack([map_coordinates(a,ind,order=3) for a in f.transpose(2,0,1)[18:-18]])
    def four(a):
        return np.fft.rfft(a,norm='forward',axis=-1)[...,1:7].transpose(2,0,1)
    x,y=sample('Bx'),sample('By')
    rr=four(x*c+y*h)
    pp=four(y*c-x*h)
    zz=four(sample('Bz'))
    nn=four(sample('rho')/q)
    ep=four(sample('Ey')*c-sample('Ex')*h)
    return dict(Bpsi=bz*rr-br*zz,Bpar=br*rr+bz*zz,Bphi=pp,dn=nn,Ephi=ep)
def interp_leg(f,r0):
    v=(f[len(z)//2]+f[len(z)//2-1])*.5
    return CubicSpline(r[0],v)(r0)
def eval_case(job):
    peak=[];legs=[];wall=[];init={}
    for step in (0,3200,4800,6400,8000):
        _,t,axes,d=read_plot(base/('job-'+job)/'fields'/('step%06d'%step),['Bx','By','Bz','rho','Ex','Ey','Ez'])
        er=np.hypot((x[:,None,None]*d['Ey']-x[None,:,None]*d['Ex'])/R[:,:,None],d['Ez'])
        bn=(x[:,None,None]*d['Bx']+x[None,:,None]*d['By'])/R[:,:,None]
        if not step:bn0=bn
        dbn=bn-bn0
        eg=np.sqrt(sum(d['E'+l]**2 for l in 'xyz'))
        hot=np.unravel_index((eg*reg[:,:,None]).argmax(),eg.shape)
        loc=np.unravel_index(np.where(reg[:,:,None],d['rho'],np.inf).argmin(),eg.shape)
        wall.append(dict(ns=step/2,Et_max=er[near].max(),Et_rms=np.mean(er[near]**2)**.5,
            deltaBn_max=abs(dbn[near]).max(),deltaBn_rms=np.mean(dbn[near]**2)**.5,
            total_E=eg[hot],r_E=R[hot[:2]],z_E=axes[2][hot[2]],n_min=d['rho'][loc]/q,r_n=R[loc[:2]],z_n=axes[2][loc[2]]))
        if step==3200:continue
        for mm in (0,25,50):
            a=projected(d,mm)
            if not step:init[mm]=a;continue
            for m in range(1,7):
                vals={k:(a[k]-init[mm][k])[m-1] for k in a}
                p=np.stack([abs(vals[k])**2 for k in ['Bpsi','Bpar','Bphi']])
                en=p*r*mask;tot=en.sum()
                i=np.unravel_index((p.sum(0)*mask).argmax(),r.shape)
                f=en.sum((1,2))/tot
                meta=dict(ns=step/2,n=m,sigma=mm)
                peak.append(dict(**meta,fpsi=f[0],fpar=f[1],fphi=f[2],weak=en[:,b<.02].sum()/tot,
                      outer=en[:,r>ro].sum()/tot,ring=en[:,U>.8].sum()/tot,edge=en[:,U<.2].sum()/tot,
                      r_peak=r[i],z_peak=z[i],u_peak=U[i],B_amp=np.sqrt(p[:,i[0],i[1]].sum())))
                for k in [.2,.4,.6,.8]:
                    fn=lambda a:u(a,0)-k
                    ri=brentq(fn,.005,ro);re=brentq(fn,ro,.41)
                    for name in ['dn','Ephi','Bpar']:
                        v=vals[name]
                        inner=interp_leg(v,ri);outer=interp_leg(v,re)
                        legs.append(dict(**meta,u=k,field=name,r_in=ri,r_out=re,amp_in=abs(inner),amp_out=abs(outer),
                            ratio=abs(inner/outer),phase_deg=np.angle(inner*np.conj(outer),deg=True),
                            min_over_peak=min(abs(inner),abs(outer))/abs(v[mask]).max()))
        print('projection',step,flush=True)
    for k,rows in [('polarization',peak),('legs',legs),('near_wall',wall)]:write(k,rows)
if __name__=='__main__':eval_case(sys.argv[1])

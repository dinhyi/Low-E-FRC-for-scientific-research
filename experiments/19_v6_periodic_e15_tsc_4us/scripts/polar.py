"""Spatial interpretation only. Evaluate regular cells, never infer native EB BC from a cut cell."""
from pathlib import Path
import runpy
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name('analyze.py'))).items() if not k.startswith('_')})
from scipy.interpolate import RectBivariateSpline
u=lambda r,z:4*(r/.4)**2*(1-(r/.4)**2-(z/.6)**2)
ro=.4/np.sqrt(2)
z,r=np.meshgrid((np.arange(124)-61.5)*.01,np.arange(.005,.42001,.005),indexing='ij')
rad=-r*z/.6**2;axial=2*(r/.4)**2+(z/.6)**2-1
rad*=.7662207142755214;axial*=.7662207142755214
b=np.hypot(rad,axial);br=rad/b;bz=axial/b
U=u(r,z);mask=(U>0)
angle=np.arange(128)*np.pi/64
c,h=np.cos(angle),np.sin(angle)
ind=np.stack([r[0,:,None]*v/.01+79.5 for v in (c,h)])
x=(np.arange(128)-63.5)*.01
xy=np.hypot(abs(x[:,None])+.005,abs(x[None,:])+.005)
reg=np.ones((160,160),dtype=bool)
def projected(d,mm):
    den=gaussian_filter(reg.astype(float),mm/10,mode='constant') if mm else 1
    def sample(v):
        f=d[v]*reg[:,:,None]
        if mm:
            f=gaussian_filter(f,mm/10,mode=['constant','constant','wrap'])/np.maximum(den[:,:,None],1e-16)
        return np.stack([map_coordinates(a,ind,order=3) for a in f.transpose(2,0,1)[58:-58]])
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
        _,t,axes,d=read_plot(base/('job-'+job)/'8000/fields'/('step%06d'%step),['Bx','By','Bz','rho','Ex','Ey','Ez'])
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
    for k,rows in [('polarization',peak),('legs',legs)]:write(k,rows)
if __name__=='__main__':eval_case(sys.argv[1])

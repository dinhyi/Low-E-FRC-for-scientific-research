"""A18_10 loaded from the experiment 08 Green expansion. Same outer continuation as V3."""
from equilibrium import Smooth, Hill, basis, MU, Q
from pathlib import Path
import json, numpy as np
from scipy.special import eval_legendre
from scipy.interpolate import RectBivariateSpline

class A18(Smooth):
    def __init__(self):
        Hill.__init__(self)
        root=Path(__file__).resolve().parent
        cfg=json.loads((root/'selected.json').read_text())['A18_10']
        self.width,self.b,self.c,self.d=cfg['params']
        assert [cfg[k] for k in ('E','ps','rs_m','np_m3','Ti_eV','Te_eV')]==[1,.1,.4,2e21,750,150]
        raw=np.loadtxt(root/cfg['coefficients'],delimiter=',',skiprows=1)
        s,A=raw[:,0],raw[:,1:]
        n,k=576,64
        ell=2*np.arange(k)
        assert A.shape==(721,k)
        np.testing.assert_allclose(s,np.arange(721)/n)
        self.constant=cfg['B_ext_T']/2
        self.shaping=cfg['CD_T']
        self.psi0=-cfg['psi_O_Wb_per_radian']
        self.scale=cfg['scale_T']
        ss=np.arange(-3,2*n+1)/n
        q=np.abs(ss)
        full=A[np.minimum(np.abs(np.arange(-3,2*n+1)),len(s)-1)].copy()
        full[q>s[-1]]=A[-1]*(s[-1]/q[q>s[-1],None])**(ell+3)
        mu=-np.cos(np.linspace(0,np.pi,16*k+1))
        self.interp=RectBivariateSpline(ss,mu,full@basis(mu,ell).T)
        rv=np.arange(n,4*n+1)/n
        tail=A[-1]*(s[-1]/rv[:,None])**(ell+3)
        self.exterior=RectBivariateSpline(rv,mu,(tail*(ell+1)*rv[:,None])@eval_legendre(ell+1,mu[:,None]).T)
        from scipy.optimize import minimize_scalar
        self.ro=minimize_scalar(lambda r:-float(self.normalized_flux(r,0.)),bounds=(.26,.32),method='bounded',options={'xatol':1e-12}).x
        self.options=dict(profile='A18_10',params=cfg['params'],resolution=n,count=k)
        np.testing.assert_allclose([self.bc,self.normalized_flux(.4,0.),self.normalized_flux(self.ro,0.),self.potential_factor(0,.4)],[.5133699859,0,1,0],atol=2e-8)
    def density(self,r,z):
        u=self.normalized_flux(r,z)
        t=np.clip(u/self.width,0,1)
        y=np.where(u>=self.width,u-self.width/2,self.width*t**4*(2.5-3*t+t*t))/(1-self.width/2)
        f=(np.tanh(self.b+self.c*y+self.d*y**3)-np.tanh(self.b))/(np.tanh(self.b+self.c+self.d)-np.tanh(self.b))
        return self.bg+(self.peak-self.bg)*f
    def report(self):
        out=Hill.report(self)
        for key in ('mean_inside_m3','edge_scale_m'):del out[key]
        out.update(uniform_Bz_T=2*self.constant,radius_O_m=self.ro,shaping_F_T=self.shaping,model='A18_10',options=self.options)
        return out

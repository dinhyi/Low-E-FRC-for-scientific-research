"""R25_100_m450_10 loaded from the experiment 11 Green expansion. Same outer continuation as V3."""
from equilibrium import Smooth, Hill, basis, MU, Q
from pathlib import Path
import json, numpy as np
from scipy.special import eval_legendre
from scipy.interpolate import RectBivariateSpline

class R25(Smooth):
    def __init__(self):
        Hill.__init__(self)
        root=Path(__file__).resolve().parent
        cfg=json.loads((root/'selected.json').read_text())['R25_100_m450_10']
        from scipy.interpolate import BPoly,CubicSpline
        from numpy.polynomial import Chebyshev
        self.width,ps,*coef=cfg['params']
        w=self.width
        assert w==.25 and ps==.1
        H=Chebyshev([0,*coef],domain=[w,1])
        H=H-H(1.)
        v=np.exp(H(w))
        d=H.deriv()
        bridge=BPoly.from_derivatives([0,w],[[ps,0.,0.],[v,v*d(w),v*(d(w)**2+d.deriv()(w))]])
        u=np.linspace(0,1,401)
        self.pressure=CubicSpline(u,np.where(u<w,bridge(np.minimum(u,w)),np.exp(H(np.maximum(u,w)))),bc_type=((1,0.),(1,d(1.))))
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
        self.options=dict(profile='R25_100_m450_10',params=cfg['params'],resolution=n,count=k)
        np.testing.assert_allclose([self.bc,self.normalized_flux(.4,0.),self.normalized_flux(self.ro,0.),self.potential_factor(0,.4)],[.5861562572814955,0,1,0],atol=2e-8)
    def density(self,r,z):
        u=self.normalized_flux(r,z)
        return self.peak*self.pressure(np.maximum(0.,u))
    def ramp(self):
        from scipy.optimize import brentq
        p=lambda r:self.normalized_flux(r,0.)
        cut=brentq(lambda r:p(r)-self.width,self.ro,.4)
        ratio=lambda r:r*self.pressure(p(r),1)/(cut*self.pressure(self.width,1))
        return [brentq(lambda r:ratio(r)-v,cut,.4) for v in (.9,.1)]
    def report(self):
        out=Hill.report(self)
        for key in ('mean_inside_m3','edge_scale_m'):del out[key]
        out.update(uniform_Bz_T=2*self.constant,radius_O_m=self.ro,shaping_F_T=self.shaping,model='R25_100_m450_10',options=self.options)
        return out

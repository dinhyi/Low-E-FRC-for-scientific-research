"""Axisymmetric ellipsoidal Hill equilibrium, SI units. No simulation submission."""
import numpy as np
from scipy.constants import mu_0 as mu, elementary_charge as e, proton_mass as mp
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import cumulative_simpson
a=.40
n=2e21
dp=n*.9*900*e

class Hill:
    # F=psi/r^2, Bz=2F+r Fr, Br=-r Fz
    def __init__(self,E,N=16384):
        self.E=E
        self.bc=np.sqrt(8*mu*dp/(4+1/E**2))
        self.scale=self.bc*(4+1/E**2)*E/4
        w=np.linspace(0,1/E,N+1)
        d=1-(E*E-1)*w*w
        g=2*w*w/d**2
        kernels=np.array([g,g*w*w/d,g*w*w,g*d,g*d*w*w])
        self.table=CubicHermiteSpline(w,cumulative_simpson(kernels,x=w,axis=1,initial=0).T,kernels.T)
        m,b,c,*_=self.scale*self.table(1/E)
        self.f0=m-self.bc/2
        self.h=self.bc/(2*E**2)-c
        assert abs(self.bc/2-b+self.h/4)<1e-10
        self.tau=1e6*a*np.sqrt(mu*mp*n)/self.bc
        self.phi=1e3*np.pi*a*a*self.bc/4
    def confocal(self,r,z):
        x=(r/a)**2;y=(z/a)**2;E2=self.E**2
        b=x+y-1-E2
        lam=np.maximum(0,(b+np.sqrt(np.maximum(0,b*b+4*(E2*(x-1)+y))))*.5)
        return np.moveaxis(self.table(1/np.sqrt(E2+lam)),-1,0)*self.scale
    def free(self,r,z):
        x=(r/a)**2;y=(z/a)**2
        m,j,k,*_=self.confocal(r,z)
        return self.f0+self.h*(y-x/4)-m+j*x+k*y
    def rho(self,r,z):
        return np.hypot(r,z/self.E)/a
    def density(self,r,z):
        return n*(.1+.9*4*(r/a)**2*np.maximum(0,1-self.rho(r,z)**2))
    def shell(self,r,z,L,inner=.52,outer=.76,end=None):
        # Inner and outer surfaces are ellipsoids. Linear distance along each ray.
        q=self.rho(r,z)
        Z=min(outer*self.E,L-.04) if end is None else end
        qo=np.hypot(r/outer,z/Z)
        ratio=np.divide(qo,q,out=np.zeros_like(qo),where=q>0)
        t=np.clip((q-inner/a)*ratio/(1-inner/a*ratio),0,1)
        return t*t*t*(10+t*(-15+6*t))
    def F(self,r,z,L,Bfar,**kw):
        t=self.shell(r,z,L,**kw)
        return (1-t)*self.free(r,z)+t*Bfar/2
    def V(self,r,z):
        # Valid only outside the plasma. B = grad V before shielding.
        x=(r/a)**2;y=(z/a)**2
        _,_,k,h,l=self.confocal(r,z)
        return z*(2*self.f0+self.h*(2*y/3-x)+h-x*k-y*l)

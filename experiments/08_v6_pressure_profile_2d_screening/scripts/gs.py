"""V6 local pressure scan. Coordinates r,z in units of rs. Negative closed flux."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.constants import elementary_charge as q, mu_0 as mu0
from functools import lru_cache
from scipy.special import roots_gegenbauer
HOME=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HOME.parents[1]/'v3'))
from solver import basis, slope, profile
sys.path.pop(0)
a=.4
pmax=2e21*900*q
gamma=5/3

@lru_cache(maxsize=3)
def operators(n,k,end):
    s=np.arange(round(n*end)+1)/n
    x,w=np.polynomial.legendre.leggauss(4)
    t=(s[:-1,None]+(x+1)/(2*n)).ravel()
    w=np.tile(w/(2*n),len(s)-1)
    ell=np.arange(0,2*k,2)
    mu,b=roots_gegenbauer(4*k,1.5)
    mu,b=mu[2*k:],b[2*k:]
    Y=basis(mu,ell)
    proj=Y*b[:,None]
    proj/=np.sum(Y*proj,axis=0)
    # Bounded powers only at tiny radii for very high l, where angular
    # coefficients vanish. Same radial Green kernel as v3 at resolved radii.
    tl=np.maximum(t[:,None],np.exp(-630/np.maximum(ell,1)))
    sl=np.maximum(s[:,None],np.exp(-630/np.maximum(ell,1)))
    inn=(w*t**4)[:,None]*tl**ell
    out=(w*t)[:,None]*tl**(-ell)
    L=sl**(-ell)/(2*ell+3)/np.where(s[:,None]==0,1,s[:,None]**3)
    U=sl**ell/(2*ell+3)
    U[0,1:]=0
    r2=t[:,None]**2*(1-mu**2)
    H=t[:,None]**2-1.25*r2
    return s,t,ell,Y,proj,inn,out,L,U,r2,H,basis(0.,ell),basis(1.,ell)


class Law:
    # f=(p-p_sep)/(p_peak-p_sep)
    def __init__(self,family,pars=()):
        self.family,self.pars=family,pars
    def both(self,u):
        u=np.asarray(u)
        if self.family=='Hill':return np.maximum(u,0.),(u>0)*1.
        if self.family=='Smooth':return profile(u,.6),slope(u,.6)
        w,*h=self.pars
        t=np.clip(u/w,0,1)
        y=np.where(u>=w,u-w/2,w*t**4*(2.5-3*t+t*t))/(1-w/2)
        dy=t**3*(10-15*t+6*t*t)/(1-w/2)
        if self.family=='A':
            b,c,d=h
            v=np.tanh(b+c*y+d*y**3)
            M=np.tanh(b+c+d)-np.tanh(b)
            return (v-np.tanh(b))/M,dy*(c+3*d*y*y)*(1-v*v)/M
        if self.family=='C':
            b,c=h
            v=np.exp(-b*y)
            return (1-c)*y+c*(1-v)/(1-np.exp(-b)),dy*((1-c)+c*b*v/(1-np.exp(-b)))
        if self.family=='P':
            b,c=h
            return (1-c)*y+c*y**b,dy*((1-c)+b*c*y**(b-1))
        raise ValueError(self.family)


class GS:
    def __init__(self,law,E=1,n=96,k=14,tol=2.e-10,initial=None):
        self.law,self.E,self.n,self.k=law,E,n,k
        s,t,ell,Y,proj,inn,out,L,U,r2,H,X,Z=operators(n,k,max(1.25,E+.25))
        if initial is None:
            u=4*r2*(1-r2-(t[:,None]**2-r2)/E**2)
        else:u=initial
        diffs=[];targets=[]
        for it in range(180):
            src=law.both(u)[1]
            # Set vacuum beyond the first separatrix along each ray.
            if it>0:src=np.where(np.minimum.accumulate(u,axis=0)<=0,0.,src)
            b=src@proj
            left=(inn*b).reshape(-1,4,k).sum(axis=1)
            right=(out*b).reshape(-1,4,k).sum(axis=1)
            A=np.zeros_like(L)
            A[1:]=np.cumsum(left,axis=0)*L[1:]
            A[:-1]+=np.cumsum(right[::-1],axis=0)[::-1]*U[:-1]
            D=float((A[round(n*E)]@Z-A[n]@X)/(E**2+.25))
            F=float(A[n]@X+D/4)
            spline=CubicSpline(s,s*s*(A@X-F+D*s*s/4))
            roots=spline.derivative().roots(extrapolate=False)
            roots=roots[(roots>0)&(roots<1)]
            if not roots.size:raise ValueError('no O')
            xo=roots[np.argmax(spline(roots))]
            M=spline(xo).item()
            if M<=0 or not np.isfinite(M):raise ValueError('nonpositive M')
            val=CubicSpline(s,A,axis=0,bc_type=('clamped','not-a-knot'))(t)
            new=r2*(val@Y.T-F-D*H)/M
            res=new-u
            err=np.max(abs(res))
            if err<tol:break
            g=u+.62*res
            if it:
                diffs.append((res-prev).ravel());targets.append((g-last).ravel())
                diffs=diffs[-6:];targets=targets[-6:]
                mat=np.array(diffs)
                R=mat@mat.T
                alpha=np.linalg.solve(R+np.eye(len(R))*1e-12*max(np.trace(R),1e-24),mat@res.ravel())
                u=g-(alpha@np.array(targets)).reshape(g.shape)
            else:u=g
            prev,last=res,g
        else:raise ValueError(f'no convergence {err:.3g}')
        Hax=A@Z-F-D*s*s
        if Hax[:round(E*n)].min()<=0 or Hax[round(E*n)+1]>=0:raise ValueError('extra axial root')
        if src[-8:].max()>1e-10 or new.max()>1.0005 or F<0:raise ValueError('invalid boundary')
        self.s,self.ell,self.A,self.D,self.F,self.M,self.xo=s,ell,A,D,F,M,xo
        self.hax=Hax
        self.err,self.it,self.u=err,it+1,new
        mu=np.linspace(-1,1,12*k+1)
        self.interp=RectBivariateSpline(s,mu,A@basis(mu,ell).T)
    def flux(self,r,z):
        R=np.hypot(r,z)
        return r**2*(self.interp.ev(R,z/np.maximum(R,1e-25))-self.F-self.D*(z*z-.25*r*r))/self.M
    def scales(self,ps):
        scale=np.sqrt(mu0*pmax*(1-ps)/self.M)
        return 2*np.pi*self.M*scale*a*a*1e3,-2*scale*(self.A[0,0]-self.F),2*scale*self.F,scale*self.D
    def volume(self,u,N):
        # Integrate the volume swept by the closed contour revolving around z.
        theta=(np.arange(N)+.5)*np.pi/N
        x,y=np.cos(theta),np.sin(theta)
        def val(d):return self.flux(self.xo+d*x,d*y)
        lim=np.minimum(-self.xo*x+np.sqrt(self.s[-1]**2-(self.xo*y)**2),self.xo/np.maximum(-x,.001))
        Q=np.linspace(0,1,161)[:,None]*lim
        P=val(Q)
        if np.min(P[0])<u.max():raise ValueError('no bracket')
        hi=np.empty((len(u),N));lo=hi.copy()
        for j in range(N):
            h=np.flatnonzero(P[:,j]<=1e-14)
            m=h[0]+1 if h.size else len(Q)
            if not h.size:raise ValueError('open contour')
            if np.max(np.diff(P[:m,j]))>1e-5:raise ValueError('folded contour')
            i=np.searchsorted(-P[:m,j],-u)
            hi[:,j],lo[:,j]=Q[i,j],Q[i-1,j]
        b=val(lo);c=val(hi)
        for _ in range(9):
            d=lo+(hi-lo)*(b-u[:,None])/(b-c)
            v=val(d)
            if np.max(abs(v-u[:,None]))<1e-12:break
            # Secant; starting pair lies in a dense bracket.
            lo,hi,b,c=hi,d,c,v
            done=abs(c-u[:,None])<1e-13
            b=np.where(done,c+1,b)
            lo=np.where(done,d,lo)
        if np.max(abs(v-u[:,None]))>2e-10:raise ValueError('volume inversion')
        return (2*np.pi)**2*a**3*np.mean(self.xo*d**2/2+x*d**3/3,axis=1)
    def geometry(self,u,N=128,h=.001):
        points,ix=np.unique(np.round(u[:,None]+np.arange(-2,3)*h,11),return_inverse=True)
        l,b,t,f,g=self.volume(points,N)[ix.reshape(len(u),5)].T
        der=(l-8*b+8*f-g)/(12*h)
        d2=(-l+16*b-30*t+16*f-g)/(12*h*h)
        if np.any(der>=0):raise ValueError('volume orientation')
        return -d2/der,-der

"""Axisymmetric free-boundary Hill pressure family in a perfectly conducting cylinder."""
from pathlib import Path
import numpy as np
from scipy.constants import mu_0 as mu, e, m_p
from scipy.special import j1, jn_zeros
from scipy.fft import dct,idct
from scipy.interpolate import RectBivariateSpline, CubicSpline
from scipy.optimize import minimize_scalar
a=.40
npk=2e21
dp=.9*npk*900*e
out=Path(__file__).resolve().parents[1]
class Tube:
    def __init__(self,rw,N=80,E=1.5,L=1.8,periodic=False,nr0=None):
        self.N=N; self.rw=rw; self.E=E; self.L=L
        self.periodic=periodic
        nr=nr0 or round(rw/a*N); nz=round(L*N)
        self.x=x=np.linspace(0,rw/a,nr+1); self.z=z=np.arange(nz+1)/N
        assert np.allclose([x[-1],z[-1],round(E*N)/N],[rw/a,L,E],atol=1e-12)
        i=np.arange(nr)
        self.up=up=(i+.5)**3/np.maximum(i**3+.25*i,.01); up[0]=8.
        self.lo=lo=(i-.5)**3/np.maximum(i**3+.25*i,.01); lo[0]=0.
        self.scale=(nr/(rw/a)/N)**2
        up*=self.scale;lo*=self.scale
        modes=2*np.arange(nz+1) if periodic else 2*np.arange(nz)+1
        inv=(up+lo)[:,None]+4*np.sin(np.pi*modes/(4*nz))**2
        inv[0]=1/inv[0]
        for k in range(1,nr): inv[k]=1/(inv[k]-lo[k]*up[k-1]*inv[k-1])
        self.inv=inv
        k=jn_zeros(1,1)[0]/x[-1]
        self.H=np.r_[1.,2*j1(k*x[1:])/(k*x[1:])][:,None]*np.cosh(k*z)/np.cosh(k*L)
        if periodic: # auxiliary shape removed by zeroing A in wall-radius search
            self.H=np.r_[1.,2*j1(k*x[1:])/(k*x[1:])][:,None]*np.cos(np.pi*z/L)
    def poisson(self,rhs):
        # even about z=0, odd about z=L
        if self.periodic:b=dct(rhs[:-1],type=1,axis=1)
        else:b=dct(np.pad(rhs[:-1,:-1],((0,0),(0,1))),type=1,n=2*len(self.z)-1,axis=1)[:,1::2].copy()
        b/=self.N**2
        b[0]*=self.inv[0]
        for k in range(1,len(b)): b[k]=(b[k]+self.lo[k]*b[k-1])*self.inv[k]
        for k in range(len(b)-2,-1,-1): b[k]+=self.up[k]*self.inv[k]*b[k+1]
        if self.periodic:return np.pad(idct(b,type=1,axis=1),((0,1),(0,0)))
        t=np.zeros((len(self.x),2*len(self.z)-1))
        t[:-1,1::2]=2*b
        return idct(t,type=1,axis=1)[:,:len(self.z)].copy()
    def fraction(self,F):
        fx,fz=np.gradient(F)
        fx[0]=0;fz[:,0]=0
        if self.periodic:fz[:,-1]=0
        h=np.maximum(np.maximum(abs(fx),abs(fz)),1e-14)
        l=np.minimum(abs(fx),abs(fz))
        v=np.maximum(0,.5*(h+l)-abs(F))
        small=np.where(v<l,.5*(v/h)*(v/np.maximum(l,1e-30)),(v-l/2)/h)
        return np.where(F>=0,1-small,small)
    def solve(self):
        N=self.N; H=self.H; iz=round(N*self.E)
        F=(1-self.x[:,None]**2-(self.z/self.E)**2)/10
        history=[]
        heq=CubicSpline(self.x,H[:,0])(1.)
        for it in range(180):
            S=self.fraction(F)
            U=self.poisson(S)
            ueq=CubicSpline(self.x,U[:,0])(1.)
            self.A=(ueq-U[0,iz])/(H[0,iz]-heq)
            self.C=-ueq-self.A*heq
            T=U+self.C+self.A*H
            r=T-F
            self.err=abs(r).max()
            if self.err<3e-12:break
            history=(history+[(T,r)])[-6:]
            R=np.stack([q.ravel() for _,q in history])
            G=R@R.T; w=np.linalg.solve(G+np.eye(len(R))*np.trace(G)*1e-13,np.ones(len(R)))
            F=sum(c*f for c,(f,_) in zip(w/w.sum(),history))
        self.it=it; self.F=F; self.S=S
        self.spl=RectBivariateSpline(self.x,self.z,F)
        opt=minimize_scalar(lambda x:-x*x*self.spl.ev(x,0),bounds=(0,1),method='bounded',options={'xatol':1e-12})
        self.xo=opt.x; self.M=-opt.fun;self.K=np.sqrt(mu*dp/self.M)
        return self

    def volume(self,u,nt):
        theta=(np.arange(nt)+.5)*np.pi/nt
        c,s=np.cos(theta),np.sin(theta)
        def val(t):
            x=self.xo+t*c
            return x*x*self.spl.ev(x,t*s)/self.M
        limit=np.minimum(self.L/s,np.where(c<0,-self.xo/c,(self.x[-1]-self.xo)/c))
        Q=np.linspace(0,1,160)[:,None]*limit
        v=val(Q)
        hi=np.empty((len(u),nt));lo=hi.copy()
        for j in range(nt):
            m=np.flatnonzero(v[:,j]<=1e-10)[0]+1
            assert np.diff(v[:m,j]).max()<1e-7
            idx=np.searchsorted(-v[:m,j],-u)
            hi[:,j]=Q[idx,j];lo[:,j]=Q[idx-1,j]
        b=val(lo);h=val(hi)
        for _ in range(12):
            t=lo+(hi-lo)*(b-u[:,None])/(b-h)
            v=val(t)
            if abs(v-u[:,None]).max()<1e-12:break
            lo,hi,b,h=hi,t,h,v
            ok=abs(h-u[:,None])<1e-13
            b=np.where(ok,h+1,b);lo=np.where(ok,t,lo)
        assert abs(v-u[:,None]).max()<1e-10
        return (2*np.pi)**2*a**3*np.mean(self.xo*t**2/2+c*t**3/3,axis=1)
    def criterion(self,nt,h):
        u=np.linspace(.02,.98,97)
        points,ix=np.unique(np.round(u[:,None]+np.arange(-2,3)*h,11),return_inverse=True)
        l,b,t,f,g=self.volume(points,nt)[ix.reshape(len(u),5)].T
        der=(l-8*b+8*f-g)/(12*h)
        d2=(-l+16*b-30*t+16*f-g)/(12*h*h)
        assert np.all(der<0)
        G=-d2/der;P=.6/(u+1/9)
        return np.array([u,-der,G,P,G-P]).T
def matched(N,L=2.):
    from scipy.optimize import brentq
    def make(r):return Tube(r,N,L=L,periodic=True,nr0=round(1.3*N)).solve()
    return make(brentq(lambda r:make(r).A,.46,.56,xtol=1.e-11))


def diagnose(g,tag):
    N=g.N; x=g.x; z=g.z
    F=g.F; X=x[:,None]
    Bz=-g.K*(2*F+X*g.spl(x,z,dx=1))
    Br=g.K*X*g.spl(x,z,dy=1);Br[:,0]=0
    if g.periodic:Br[:,-1]=0
    B=np.hypot(Br,Bz); u=X**2*F/g.M
    M=g.M; K=g.K
    p=1/9+np.maximum(0,u)
    J=-K*X/(a*mu)*(F>1e-12)
    # Direct discrete GS residual on the half domain, with volume-fraction source.
    Lr=g.up[:,None]*np.diff(F,axis=0)+g.lo[:,None]*(np.roll(F,1,axis=0)[:-1]-F[:-1])
    Lz=np.diff(np.pad(F[:-1],((0,0),(1,1)),mode='reflect'),2,axis=1)
    R=(Lr+Lz)*N**2+g.S[:-1]
    if not g.periodic:R=R[:,:-1]
    from scipy.optimize import brentq
    rs=a*brentq(lambda t:g.spl.ev(t,0),.7,x[-1])
    zs=a*brentq(lambda t:g.spl.ev(0,t),1.,z[-1])
    assert g.err<1e-10 and F[:,-1].max()<0 and F[-1].max()<0
    # Every superlevel section must connect to the axis, no other lobe.
    assert not np.any(np.diff((F>1e-10).astype(int),axis=0)>0)
    assert not np.any(np.diff((F>1e-10).astype(int),axis=1)>0)
    C=g.criterion(256,.002)
    D=C[:,-1];V=C[:,0]
    Dtest=g.criterion(128,.004)[:,-1]
    Sstar=a*np.sqrt(mu*npk*e**2/m_p)
    tau=1e6*a*np.sqrt(mu*npk*m_p)/abs(Bz[0,0])
    case=dict(case=tag,N=N,h_r_mm=a*x[1]*1000,h_z_mm=a*z[1]*1000,rw_m=g.rw,
        gap=g.rw/a-1,Lz_m=a*z[-1],A=g.A,C=g.C,K_T=K,M=M,
        rs_m=rs,zs_m=zs,E=zs/rs,RO_m=a*g.xo,phi_mWb=2e3*np.pi*a*a*K*M,
        psi_wall_Wb_per_rad=-K*g.rw**2*g.C,Bz0_T=Bz[0,0],Bw_mid_T=Bz[-1,0],
        Bw_min_T=Bz[-1].min(),Bw_max_T=Bz[-1].max(),Bmax_T=B.max(),
        Bw_normal_max_T=abs(Br[-1]).max(),tau_A_us=tau,Sstar=Sstar,Sstar_over_E=Sstar/g.E,
        D_min=D.min(),u_min=V[D.argmin()],D_max=D.max(),Dpos_pct=100*np.mean(D>0),
        D_max_diff=abs(D-Dtest).max(),gs_residual_max=abs(R).max(),gs_rms=np.sqrt(np.mean(R**2)),
        fixed_residual=g.err,iterations=g.it+1)
    if N==320:
        base=out/'results'
        np.savetxt(base/(tag+'_D.csv'),C,delimiter=',',header='u,minus_Vprime_m3,geometry,pressure,D',comments='')
        np.savetxt(base/(tag+'_mid.csv'),np.c_[x*a,u[:,0],Bz[:,0],npk*.9*p[:,0],J[:,0]/1e6],
            delimiter=',',header='r_m,u,Bz_T,ni_m3,Jphi_MA_m2',comments='')
        np.savez_compressed(base/(tag+'.npz'),r_m=x*a,z_m=z*a,F=F,psi_Wb_per_rad=-a*a*K*M*u,
                            Br_T=Br,Bz_T=Bz,ni_m3=npk*.9*p,K_T=K,M=M)
    return case

def main():
    import csv
    rows=[]
    for N in [80,160,320]:
        for tag,rw in [('wall46',.46),('wall50',.50),('wall56',.56),('periodic',None)]:
            g=Tube(rw,N).solve() if rw else matched(N)
            row=diagnose(g,tag)
            rows.append(row)
            print(N,tag,*[round(row[k],7) for k in ['rw_m','phi_mWb','Bmax_T','D_min','D_max_diff','gs_residual_max']],flush=True)
        with (out/'results'/'equilibria.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)

if __name__=='__main__':main()

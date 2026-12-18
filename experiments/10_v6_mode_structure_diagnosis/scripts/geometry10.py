"""Equilibrium geometry. Use the original Green solutions read-only."""
from pathlib import Path
import sys, json
import numpy as np
import pandas as pd
from scipy.interpolate import RectBivariateSpline
from functools import lru_cache
E=Path(__file__).resolve().parents[1]
D=E/'results'
E9=next(E.parent.glob("09_*"))
sys.path[:0]=[str(E9/'scripts'),str(E.parents[1]/'v3')]
from equilibrium import Hill,Smooth,MU,Q
from a18 import A18
cases=['Hill','Smooth','A18']
ident=['Hill000_10','Smooth001_10','A18_10']
reference=pd.read_csv(next(E.parent.glob('08_*'))/'results/screening.csv').set_index('case_id')
@lru_cache(None)
def eq(tag):
    m=dict(Hill=Hill,Smooth=Smooth,A18=A18)[tag]()
    mro=m.report()['radius_O_m']
    psi=lambda r,z:r*r*m.potential_factor(r,z)
    u=lambda r,z:-psi(r,z)*2*np.pi/m.flux
    dm=reference.loc[ident[cases.index(tag)],'u_at_D_min']
    assert abs(u(mro,0)-1)<1e-7 and abs(u(.4,0))<1e-6
    def frame(r,z):
        h=1.e-5
        br=-(psi(r,z+h)-psi(r,z-h))/(2*h*r)
        bz=(psi(r+h,z)-psi(r-h,z))/(2*h*r)
        b=np.hypot(br,bz)
        return br/b,bz/b,b
    return m,mro,u,dm,frame
@lru_cache(None)
def line(tag,level):
    model,ro,u,dm,frame=eq(tag)
    theta=np.arange(256)*2*np.pi/256
    c,s=np.cos(theta),np.sin(theta)
    low=np.zeros_like(theta)
    high=np.minimum(.48,ro/np.maximum(-c,.01))
    assert np.max(u(ro+c*high,s*high))<level
    for i in range(38):
        h=.5*(low+high)
        inside=u(ro+c*h,s*h)>level
        low=np.where(inside,h,low)
        high=np.where(inside,high,h)
    r,z=ro+c*h,s*h
    assert max(abs(u(r,z)-level))<1e-8
    dl=np.hypot(np.roll(r,-1)-r,np.roll(z,-1)-z)
    return r,z,(dl+np.roll(dl,1))/2
def components(a,r,z):
    spl=[]
    for q in a:
        spl.append((RectBivariateSpline(z,r,q.real),RectBivariateSpline(z,r,q.imag)))
    def sample(x,y):
        return np.array([re.ev(y,x)+1j*im.ev(y,x) for re,im in spl])
    return sample
def project(vals,fr,r,z):
    nr,nz,b=fr(r,z)
    rad,t,ax,density,ep=vals
    psi=nz*rad-nr*ax
    par=nr*rad+nz*ax
    # e_psi = grad psi/|grad psi| = b_z e_r - b_r e_z
    np.testing.assert_allclose(abs(psi)**2+abs(par)**2,abs(rad)**2+abs(ax)**2,rtol=1e-9,atol=1e-25)
    result=dict(Bpsi=psi,Bpar=par,Bphi=t,dn=density,Ephi=ep,X=r*ep)
    for key,v in [('vpsi',ep),('vr',nz*ep),('vz',-nr*ep)]:
        result[key]=np.divide(v,b,out=np.full(v.shape,complex(np.nan,np.nan)),where=b>=.02)
    return result,b
def frac(f,w):
    vals=np.array([np.sum(abs(f[k])**2*w) for k in ['Bpsi','Bpar','Bphi']])
    return dict(zip(['fpsi','fpar','fphi'],vals/vals.sum()))
def coherence(q,w):
    return abs(np.sum(q*w))**2/(np.sum(abs(q)**2*w)*w.sum())

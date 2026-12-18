"""Experiment 11. SI units in the solver. J in MA/m2, r in m."""
import sys,json
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.constants import proton_mass
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from scipy.integrate import trapezoid
HERE=Path(__file__).resolve().parents[1]
OUT=HERE/'results'
PREV=next(HERE.parent.glob('08_*'))
sys.path.insert(0,str(PREV/'scripts'))
from gs import GS,Law,mu0,a,pmax,gamma,basis,CubicSpline
from critical import Critical
REF=['Hill000_10','Smooth001_10','A18_10']
def make(kind,params):
    if kind=='B':return Critical(*params[:2],params[2:])
    return Law(kind,params)

def outside(g):
    # First connected zero and re-entry through the existing periodic cutoff.
    R=np.arange(0,1.9001,.002)
    mu=np.linspace(0,1,101)
    t=np.clip((R-1.3)/.6,0,1)
    A=CubicSpline(g.s,g.A,axis=0)(R)
    q=R>g.s[-1]
    A[q]=g.A[-1]*(g.s[-1]/R[q,None])**(3+g.ell)
    F=(A@basis(mu,g.ell).T-g.D*R[:,None]**2*(1.25*mu**2-.25))*(1-t**3*(10-15*t+6*t*t))[:,None]-g.F
    return dict(extra_rays=int(np.sum(np.any(np.diff((F>1e-10).astype(int),axis=0)>0,axis=0))),
                R_sep_max_m=a*max(R[np.argmax(F<=1e-10,axis=0)]))
def mid(g,ps,num=4001):
    phi,bc,be,cd=g.scales(ps)
    psi=phi*1.e-3/(2*np.pi)
    r=np.linspace(0,a,num)
    u=g.flux(r/a,0.)
    u[0]=u[-1]=0.
    y,v=g.law.both(u)
    if g.law.family=='Hill':v[[0,-1]]=1.
    J=r*pmax*(1-ps)*v/psi*1.e-6
    B=-psi*np.gradient(u,r,edge_order=2)/np.where(r==0,1,r)
    B[0]=bc
    return r,u,J,B,2e21*(ps+(1-ps)*y)
def metrics(g,ps,num=4001):
    phi,bc,be,cd=g.scales(ps)
    r,u,j,_,_=mid(g,ps,num)
    assert j.min()>-1e-5
    peak=j.max()
    i=j.argmax()
    def cross(t):
        # connected half-maximum region that contains the global peak.
        y=t*peak
        k=np.flatnonzero(j[:i]<y)[-1]
        left=np.interp(y,j[k:k+2],r[k:k+2])
        k=np.flatnonzero(j[i:]<y)
        if not len(k):return left,a
        k=k[0]+i
        return left,np.interp(y,j[k-1:k+1][::-1],r[k-1:k+1][::-1])
    lo,hi=cross(.5)
    dj=abs(np.gradient(j,r,edge_order=2))
    w={'Hill':0,'Smooth':.60}.get(g.law.family,None)
    if w is None:w=g.law.pars[0]
    rw=a if not w else a*brentq(lambda x:g.flux(x,0)-w,g.xo,1.001)
    area=trapezoid(j,r)
    center=trapezoid(r*j,r)/area
    o=g.xo*a
    ring=abs(r-o)<=.05
    return dict(phi_p_mWb=phi,B_center_T=bc,B_abs_T=abs(bc),B_ext_T=be,CD_T=cd,R_O_m=o,
        tau_A_us=1e6*a*np.sqrt(mu0*proton_mass*2e21)/abs(bc),J_peak_MAm2=peak,r_Jmax_m=r[i],
        w_J_mm=(hi-lo)*1000,left_half_m=lo,right_half_m=hi,half_bands=int(np.sum(np.diff((j>=.5*peak).astype(int))==1)),
        area_width_mm=1000*area/peak,sigma_J_mm=1000*np.sqrt(trapezoid(j*(r-center)**2,r)/area),
        grad_peak_MAm3=dj.max(),r_grad_m=r[dj.argmax()],grad_internal_MAm3=max(dj[r<=rw]),
        grad_ring_MAm3=dj[ring].max(),J_ring_MAm2=np.interp(o,r,j),ring_fraction=trapezoid(j[ring],r[ring])/area,
        edge_width_mm=1000*(a-rw),edge_10_90_mm=1000*(cross(.1)[1]-cross(.9)[1]),
        sep_jump_MAm2=j[-1],gs_residual=g.err,n_radial=g.n,harmonics=g.k)
def stability(g,ps,u,G):
    y,v=g.law.both(u)
    D=G-v/(gamma*(ps/(1-ps)+y))
    return D
def original(task):
    (kind,params,E,n,k),items=task
    g=GS(make(kind,json.loads(params)),E,int(n),int(k),tol=1.e-11 if n==576 else 2.e-10)
    out=outside(g)
    rows=[]
    for row in items:
        data=metrics(g,row['p_s'])
        rows.append(dict(case_id=row['case_id'],family=row['family'],E=E,p_s=row['p_s'],law=kind,params=params,
                    source='08',D_min=row['D_min'],u_at_D_min=row['u_at_D_min'],
                    delta_phi_08=data['phi_p_mWb']-row['phi_p_mWb'],**out,**data))
    return rows
if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    (HERE/'fig').mkdir(exist_ok=True)
    df=pd.read_csv(PREV/'results/screening.csv')
    jobs=[(key,t.to_dict('records')) for key,t in df.groupby(['law','params','E','n_radial','harmonics'])]
    rows=[]
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i,r in enumerate(pool.map(original,jobs)):
            rows.extend(r)
            if i%50==0:print(i,len(jobs),flush=True)
    t=pd.DataFrame(rows)
    assert len(t)==676 and t.case_id.is_unique
    print(abs(t.delta_phi_08).max())
    t.to_csv(OUT/'original.csv',index=False,float_format='%.13g')

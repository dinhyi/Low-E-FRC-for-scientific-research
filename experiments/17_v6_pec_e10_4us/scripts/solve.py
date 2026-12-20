from pathlib import Path
import sys,numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base.parent/'16_v6_pec_e15_close_wall_4us/scripts'))
from solve16 import Tube,design,force
design.out=base
from scipy.linalg import solve_banded
from scipy.interpolate import CubicSpline
rw=.521894377364455
def equilibrium(N):
 g=Tube(rw,N,E=1.,L=2.,periodic=True,nr0=round(1.3*N))
 # Discrete regular modified Bessel harmonic normalized to unit F at wall.
 u,l=g.up,g.lo
 mat=np.zeros((3,len(u)))
 mat[1]=u+l+4*np.sin(np.pi/(4*N))**2
 mat[0,1:]=-u[:-1];mat[2,:-1]=-l[1:]
 rhs=np.zeros(len(u));rhs[-1]=u[-1]
 y=np.r_[solve_banded((1,1),mat,rhs),1.]
 g.H=y[:,None]*np.cos(np.pi*g.z/2)
 return g.solve()

def plain(N):
 # Fix the axial null at 0.4; let the radius be set by the free boundary.
 g=Tube(rw,N,E=1.,L=2.,periodic=True,nr0=round(1.30*N))
 F=(1-g.x[:,None]**2-g.z**2)/10
 hist=[]
 from scipy.optimize import brentq
 for it in range(150):
  U=g.poisson(g.fraction(F));T=U-U[0,N];delta=T-F
  if abs(delta).max()<2e-12:break
  hist=(hist+[(T,delta)])[-6:]
  R=np.stack([v.ravel() for _,v in hist]);G=R@R.T
  alpha=np.linalg.solve(G+np.eye(len(R))*np.trace(G)*1e-13,np.ones(len(R)))
  F=sum(c*v for c,(v,_) in zip(alpha/alpha.sum(),hist))
 assert abs(delta).max()<1e-10
 return .4*brentq(CubicSpline(g.x,F[:,0]),0,rw/.4)
if __name__=='__main__':
 import csv
 rows=[]
 for N in [160,320]:
  g=equilibrium(N);v=design.diagnose(g,'periodic')
  v.update(force(g),rs_no_shaping_m=plain(N),psi_mean=-g.K*rw**2*g.C,psi_cos=-g.K*rw**2*g.A,
           fraction=abs(g.A/g.C),guide_Bz_cos=-2*g.K*g.A*g.H[0,0],hall=3*1.65*v['Bmax_T']*5e-11/(design.mu*design.e*1e20*.01**2))
  v['psi_wall_Wb_per_rad']=-g.K*rw**2*g.F[-1,0]
  rows.append(v);print(v)
  assert v['gs_residual_max']<1e-6 and abs(v['E']-1)<1e-8 and v['hall']<.1
 with (base/'results/equilibrium.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
 z=g.z*.4
 f=np.load(base/'results/periodic.npz')
 np.savetxt(base/'results/boundary.csv',np.c_[z,f['psi_Wb_per_rad'][-1],f['Br_T'][-1],f['Bz_T'][-1]],delimiter=',',header='z_m,psi_Wb_per_rad,Br_T,Bz_T',comments='')

 from shutil import copyfile
 copyfile(base/'results/periodic.npz',base/'scripts/periodic.npz')

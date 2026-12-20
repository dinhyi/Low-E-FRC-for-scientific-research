"""Periodic Hill GS solve with a single offset fixed by the axial null.
Lengths in Tube are in units of 0.4 m. Nz is the proposed 10 mm 3D cell count.
Run from this experiment. No imports write to earlier experiments.
"""
import sys,csv
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base.parent/'13_v6_pec_e15_design/scripts'))
import design
design.out=base
from design import Tube,np,mu,a,dp,RectBivariateSpline,minimize_scalar
from scipy.optimize import brentq
D=base/'results'
def save(key,rows):
 with (D/(key+'.csv')).open('w',newline='',encoding='utf-8') as f:
  wr=csv.DictWriter(f,list(rows[0]));wr.writeheader();wr.writerows(rows)
def isolated_operator(g):
 # Diagonalize the radial operator with its finite-volume symmetrizer.
 # Each exterior axial mode obeys U[j+1]=exp(-k) U[j], cosh(k)=1+lambda/2.
 from scipy.linalg import eigh_tridiagonal
 lam,V=eigh_tridiagonal(g.up+g.lo,-np.sqrt(g.up[:-1]*g.lo[1:]))
 assert lam.min()>0
 w=np.r_[1,np.cumprod(np.sqrt(g.up[:-1]/g.lo[1:]))]
 h=np.exp(-np.arccosh(1+lam*.5))
 m=len(g.z)
 inv=np.empty((len(lam),m))
 inv[:,0]=1/(2+lam)
 for j in range(1,m):
  inv[:,j]=1/(2+lam-(2 if j==1 else 1)*inv[:,j-1]-(h if j==m-1 else 0))
 def solve(S):
  u=(V.T@(w[:,None]*S[:-1]))/g.N**2
  u[:,0]*=inv[:,0]
  for j in range(1,m):u[:,j]=(u[:,j]+u[:,j-1])*inv[:,j]
  for j in range(m-2,-1,-1):u[:,j]+=(2 if j==0 else 1)*inv[:,j]*u[:,j+1]
  return np.pad((V@u)/w[:,None],((0,1),(0,0)))
 return solve

def natural(w,N,nz,ratio=1.,nr0=None,isolated=False):
 g=Tube(w,N=N,L=nz/80,periodic=True,nr0=nr0)
 if isolated:g.poisson=isolated_operator(g)
 F=(1-(g.x[:,None]/ratio)**2-(g.z/1.5)**2)/10
 hist=[]
 for i in range(120):
  S=g.fraction(F);U=g.poisson(S);T=U-U[0,int(1.5*N)]
  delta=T-F;err=abs(delta).max()
  if err<1.e-12:break
  hist=(hist+[(T,delta)])[-6:]
  A=np.stack([f.ravel() for _,f in hist]);G=A@A.T;alpha=np.linalg.solve(G+np.eye(len(A))*np.trace(G)*1e-13,np.ones(len(A)))
  F=sum(c*f for c,(f,_) in zip(alpha/alpha.sum(),hist))
 assert err<1e-10 and F[0,0]>0 and F[:,-1].max()<0 and F[-1].max()<0
 assert not any((np.diff((F>1e-10).astype(int),axis=k)>0).any() for k in (0,1))
 g.err=err;g.it=i;g.F=F;g.S=S;g.C=-U[0,int(1.5*N)];g.A=0
 g.spl=RectBivariateSpline(g.x,g.z,F)
 g.rs=a*brentq(lambda t:g.spl.ev(t,0),0,g.x[-1])
 opt=minimize_scalar(lambda x:-x*x*g.spl.ev(x,0),bounds=(0,g.rs/a),method='bounded')
 g.xo=opt.x;g.M=-opt.fun;g.K=np.sqrt(mu*dp/g.M)
 return g
def matched(N,nz,isolated=False):
 def at(w):return natural(w,N,nz,nr0=round(1.30*N),isolated=isolated)
 return at(brentq(lambda w:at(w).rs-.40,.50,.55,xtol=2e-12))

def force(g):
 # Independent centered curl B and centered pressure derivatives, SI.
 rr=g.x*a;zz=g.z*a
 R=rr[:,None];X=g.x[:,None]
 Bz=-g.K*(2*g.F+X*g.spl(g.x,g.z,dx=1));Br=g.K*X*g.spl(g.x,g.z,dy=1)
 Br[:,0]=0;Br[:,-1]=0
 pres=dp*(1/9+np.maximum(0,X**2*g.F/g.M))
 J=(np.gradient(Br,zz,axis=1)-np.gradient(Bz,rr,axis=0))/mu
 fr=J*Bz-np.gradient(pres,rr,axis=0)
 fz=-J*Br-np.gradient(pres,zz,axis=1)
 interior=np.zeros_like(g.F,bool);interior[2:-2,2:-2]=True
 core=interior&(g.F>0)
 for i in [1,2]:
  for j in [-i,i]:
   for k in [0,1]:core&=np.roll(g.F,j,axis=k)>0
 def rel(mask):
  return np.sqrt(np.sum((fr**2+fz**2)*R*mask)/np.sum(J**2*(Br**2+Bz**2)*R*mask))
 return dict(force_bulk=rel(core),force_incl_edge=rel(interior),force_peak_N_m3=np.hypot(fr,fz)[interior].max())
def detail(N,nz,w,tag):
 g=matched(N,nz) if not w else natural(w,N,nz)
 row=design.diagnose(g,tag)
 row['nominal_gap']=row.pop('gap')
 row['tau_ref_040_us']=row.pop('tau_A_us')
 row['half_period_m']=row.pop('Lz_m')
 row['Sstar_ref_040']=row.pop('Sstar')
 row['Sstar_over_E_ref']=row.pop('Sstar_over_E')
 row.update(Nz=nz,period_m=nz*.01,rs_error_mm=(g.rs-.4)*1e3,actual_gap=g.rw/g.rs-1,
            tau_actual_us=g.rs/a*row['tau_ref_040_us'],**force(g))
 row['hall_10']=3*row['Bmax_T']*1.65*5e-11/(mu*design.e*1e20*.01**2)
 return row
if __name__=='__main__':
 rows=[]
 for N in [160,320]:
  for nz,w,k in [(160,0,'ref15'),(160,.46,'close160'),(320,.46,'close320'),(320,.472,'upper320'),(320,0,'match320')]:
   v=detail(N,nz,w,k);rows.append(v);save('equilibria',rows)
   print(N,k,*[round(v[i],8) for i in ('rw_m','rs_m','phi_mWb','force_bulk','force_incl_edge','gs_residual_max','hall_10')])

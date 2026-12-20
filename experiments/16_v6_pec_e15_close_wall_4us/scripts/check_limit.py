"""Independent axial boundary check and fixed-geometry GS defect."""
from solve16 import *
def main():
 rows=[]
 for N in [80,160,320]:
  for mm in [460,472,0]:
   g=natural(mm*.001,N,160,isolated=True) if mm else matched(N,160,True)
   assert not np.any(g.S[:,-2:])
   rows.append(dict(N=N,case=mm or 'match',rw_m=g.rw,rs_m=g.rs,err=g.err,phi_mWb=2000*np.pi*a*a*g.K*g.M))
 save('infinite',rows)
 print(rows[-3:])
 rows=[]
 for nz in [144,160,200,240,320]:
  for mm in [456,460,472]:
   for seed in [.65,1.,1.12]:
    g=natural(mm*.001,80,nz,ratio=seed)
    rows.append(dict(Nz=nz,rw_mm=mm,seed=seed,rs_m=g.rs,err=g.err))
 save('seeds',rows)
 rows=[]
 for N in (80,160):
  for nz in [144,160,176,200,240,320]:
   for rw in [.456,.460,.472,matched(N,nz).rw]:
    g=Tube(rw,N,L=nz/80,periodic=True,nr0=round(1.30*N)).solve()
    # A nonzero auxiliary cosine is a volume source, not a vacuum solution.
    if g.err>=1e-10 or g.F[:,-1].max()>=0 or g.M<=0:continue
    F=g.F
    Lr=g.up[:,None]*np.diff(F,axis=0)+g.lo[:,None]*(np.roll(F,1,axis=0)[:-1]-F[:-1])
    Lz=np.diff(np.pad(F[:-1],((0,0),(1,1)),mode='reflect'),2,axis=1)
    defect=(Lr+Lz)*N**2+g.S[:-1]
    rows.append(dict(N=N,Nz=nz,rw_m=rw,A=g.A,err=g.err,resid_inf=abs(defect).max(),resid_rms=np.sqrt(np.mean(defect**2))))
 save('forced_shape',rows)
 print([v for v in rows if v['N']==160 and v['Nz']==160])
if __name__=='__main__':main()

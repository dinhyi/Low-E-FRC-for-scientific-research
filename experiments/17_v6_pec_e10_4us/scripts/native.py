"""Zero-step gate and native-field verification using the actual PEC14 mask."""
import numpy as np,sys,json
from pathlib import Path
from scipy.ndimage import map_coordinates
from scipy.integrate import cumulative_trapezoid
root,job=map(Path,sys.argv[1:3])
sys.path.insert(0,str(root/'v1'))
from plotfile import read_plot
from load14 import *
def native(step):
 a=np.empty((6,*N));mask=np.empty_like(a,dtype=np.int32);covered=np.zeros(N,bool)
 for path in Path('.').glob('native_%d_*.bin'%step):
  with path.open('rb') as h:
   dims=np.fromfile(h,'<i4',6);i,j,k=dims[3:]
   sl=tuple(slice(x,x+y) for x,y in zip(dims,dims[3:]))
   assert not covered[sl].any();covered[sl]=True
   for arr in (a,mask):
    arr[(slice(None),)+sl]=np.fromfile(h,arr.dtype,6*i*j*k).reshape(6,k,j,i).transpose(0,3,2,1)
 assert covered.all() and np.isfinite(a).all()
 return a[:3],a[3:],mask
def project(step):
 B0,_,_=native(0);B,E,flags=native(step)
 active=flags[2,:,:,0].astype(bool)
 et=[];db=[];normal=[]
 for i in (0,1):
  face=active^np.roll(active,1,i)
  for j,sel in [(1-i,face),(2,face|np.roll(face,1,1-i))]:
   assert not flags[3+j][sel].any()
   et.append(abs(E[j][sel]).max())
  db.append(abs(B[i][face]-B0[i][face]).max())
  normal.append(abs(B[i][face]).max())
 row=dict(Et=max(et),deltaBn=max(db),normal=max(normal))
 if not step:
  _,_,_,data=read_plot(Path('fields/step000000'),['rho','Bz'])
  rr=np.linspace(0,.46,241);th=np.arange(128)*np.pi/64
  X=rr[:,None]*np.cos(th);Y=rr[:,None]*np.sin(th)
  val=map_coordinates(data['Bz'],[X/dx+63.5,Y/dx+63.5,X*0+79.5],order=1)
  phi=-2e3*np.pi*cumulative_trapezoid(val.mean(1)*rr,rr,initial=0).min()
  n=np.load(Path(os.environ['LOW_E_FRC_INIT'])/'target.npy')
  for ax in range(3):n=.5*(n+roll(n,ax))
  count=np.loadtxt('diags/reducedfiles/count.txt',ndmin=2)[0]
  init=json.loads((job/'stats.json').read_text())
  row.update(phi_mWb=phi,relative=abs(phi/91.08363119372765-1),deposition_error_bg=abs(n-data['rho']/qe).max()/bg,
   count=count[2],weight_error=abs(count[4]/init['weight']-1))
 print(row,flush=True)
 (job/('native%d.json'%step)).write_text(json.dumps(row,indent=2))
 if not step:assert row['relative']<.005 and row['deposition_error_bg']<1e-10 and row['count']==init['count'] and row['weight_error']<1e-10 and max(et)==0
import os
project(int(sys.argv[3]))

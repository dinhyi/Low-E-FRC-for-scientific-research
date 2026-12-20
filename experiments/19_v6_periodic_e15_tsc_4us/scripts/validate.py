import numpy as np,re,json,sys,os
from pathlib import Path
from scipy.constants import elementary_charge as e
from scipy.ndimage import map_coordinates
from scipy.integrate import cumulative_trapezoid
root=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(root/'v1'))
from plotfile import read_plot,vismf_meta
d=Path.cwd();tmp=Path(os.environ['LOW_E_FRC19_INIT'])
n=int(sys.argv[1]);job=os.environ['SLURM_JOB_ID']
load=json.loads((tmp/'loading.json').read_text())
s=(d/'warpx.log').read_text(errors='replace')
assert 'HIP initialized with 8 devices.' in s and 'particles=393216000' in s and 'finalized' in s
assert 'Unused ParmParse Variables:' not in s and 'amrex::Abort' not in s
assert len({(d/f'device.{i}.txt').read_text().strip() for i in range(8)})==8
halves=re.findall(r'B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected substeps',s)
assert len(halves)==2*n and all(t==(('1st','2nd')[i%2],'4','0') for i,t in enumerate(halves))
folder=d/'fields/step000000'
assert len(vismf_meta(folder/'Level_0/Cell'))==8
_,t,ax,A=read_plot(folder,['rho','Bz'])
T=np.load(tmp/'target.npy')
assert A['rho'].shape==T.shape==(160,160,240)
for i in range(3):T=(T+np.roll(T,-1,i))*.5
err=abs(A['rho']-T)
r=np.arange(461)*.001;phi=np.arange(256)*np.pi/128
x,y=[r[:,None]*f(phi) for f in (np.cos,np.sin)]
z=map_coordinates(A['Bz'],[(u-v[0])/.01 for u,v in zip((x,y,x*0),ax)],order=3)
flux=float((-2000*np.pi*cumulative_trapezoid(z.mean(1)*r,r,initial=0)).max())
def data(name,stride):
    a=np.loadtxt(d/'diags/reducedfiles'/(name+'.txt'),ndmin=2)
    assert np.isfinite(a).all() and np.array_equal(a[:,0],np.arange(0,n+1,stride))
    return a
c=data('count',1);m=data('extrema',1);b=data('rho_bounds',1 if n==8000 else 20);k=data('energy',40)
report=dict(job=job,steps=n,accepted=4*len(halves),rejected=0,charge_max=float((err/T).max()),charge_L2=float(np.linalg.norm(err)/np.linalg.norm(T)),
    flux0_mWb=flux,flux_error_pct=100*(flux/96.2861346798521-1),Emax=float(m[:,5].max()),Bmax=float(m[:,9].max()),Epeak_ns=float(m[m[:,5].argmax(),0]/2),
    min_density=float(b[:,3].min()/e),low_samples=int((b[:,3]/e<1e20).sum()),count=int(c[:,2].min()),weight_change=float(abs(c[:,4:6]/load['weight']-1).max()),
    energy_pct=float(100*(k[-1,2]/k[0,2]-1)),force_L2=load['force_L2'])
ok=bool(report['charge_max']<2e-13 and report['charge_L2']<1e-14 and abs(report['flux_error_pct'])<.5 and report['Emax']<5e5 and report['low_samples']==0 and np.all(c[:,2:4]==393216000) and report['weight_change']<1e-9 and load['force_L2']<.10 and (n!=800 or abs(report['energy_pct'])<3))
report['passed']=ok
print(report,flush=True)
(d/'verdict.json').write_text(json.dumps(report,indent=2))
if n!=8000:assert ok

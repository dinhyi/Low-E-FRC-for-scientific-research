"""Audit the complete step record and assess wall-localized instability."""
import json,numpy as np,pandas as pd,re,sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
mode=sys.argv[1];p=root/'results'/mode
nt={'gate':800,'long':8000}[mode]
stride=20 if nt==800 else 100
log=(p/'steps.txt').read_text()
sacct=(p/'accounting.txt').read_text().strip().split('|')
assert sacct[1:3]==['COMPLETED','0:0'] and int((p/'exit').read_text())==0
assert 'AMReX (26.11) finalized' in log
init=json.loads((p/'stats.json').read_text())
def table(k):
    a=np.loadtxt(p/(k+'.txt'))
    assert np.array_equal(a[:,0],np.arange(nt+1)) and np.isfinite(a).all()
    return a
en=table('energy');count=table('count');ext=table('extrema')
w=pd.read_csv(p/'wall.csv')
assert np.array_equal(w.step,np.arange(0,nt+1,stride)) and np.isfinite(w).all().all()
end=[int(i) for i in re.findall(r'STEP (\d+) ends\.',log)]
sub=re.findall(r'B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected',log)
oksteps=end==list(range(1,nt+1)) and sub==[('1st','5','0'),('2nd','5','0')]*nt
drift=100*(en[:,2]/en[0,2]-1)
weight=max(abs(count[:,4]/init['weight']-1))
assert np.allclose(ext[w.step,5],w.fluid_E,rtol=2e-6,atol=1.e-4) or (ext[w.step,5]+1.e-3>=w.fluid_E).all()
# A few isolated cut cells are not evidence of a fluid cavity.
late=w.tail(6)
wall_rise=late.wall_E.iloc[-1]>2*late.wall_E.iloc[0] and (late.wall_E.diff()>0).sum()>=4
wall_runaway=(late.wall_E>late.inner_E).sum()>=4 and (wall_rise or late.wall_E.max()>2.e5)
checks=dict(steps=oksteps,particles=bool((count[:,2]==init['count']).all() and weight<1e-10),
 electric=bool(ext[:,5].max()<5e5 and not wall_runaway),
 density=bool(w.fluid_under.max()==0),
 heating=bool(drift.max()<3))
native=json.loads((p/'native10.json').read_text())
checks['native']=native['Et']==0 and native['deltaBn']==0
if mode=='gate':
 a=pd.read_csv(p/'density.csv')
 z=json.loads((p/'native0.json').read_text())
 checks['zero']=z['Et']==0 and z['deltaBn']==0 and z['normal']>0 and z['weight_error']<1e-10 and z['count']==init['count'] and z['relative']<.005 and z['deposition_error_bg']<1e-10 and 'AMReX (26.11) finalized' in (p/'zero.log').read_text()
 checks['density']=bool(checks['density'] and np.array_equal(a.step,np.arange(801)) and a.under.max()==0 and a.minimum.min()>=1e20)
 checks['cut']=bool(a.cut_min.min()>0 and np.isfinite(a).all().all() and w.cut_nmean.iloc[-1]>.90*w.cut_nmean.iloc[0])
result=dict(job=sacct[0],elapsed=sacct[3],steps=len(end),substeps=sum(int(i) for _,i,j in sub),rejected=sum(int(j) for _,i,j in sub),
 E_peak=ext[:,5].max(),E_peak_ns=ext[ext[:,5].argmax(),1]*1e9,B_peak=ext[:,9].max(),wall_peak=w.wall_E.max(),wall_peak_ns=float(w.ns[w.wall_E.idxmax()]),
 fluid_min=w.fluid_nmin.min(),wall_min=w.wall_nmin.min(),cut_min=w.cut_nmin.min(),
 max_below=int(w.fluid_under.max()),max_cut_below=int(w.cut_under.max()),count_min=int(count[:,2].min()),count_max=int(count[:,2].max()),
 weight_error=weight,energy_final_pct=drift[-1],energy_max_pct=drift.max(),energy_min_pct=drift.min(),checks=checks,passed=all(checks.values()))
if mode=='gate':
 result.update(fluid_min=a.minimum.min(),max_cut_below=int(a.cut_under.max()),cut_min=a.cut_min.min(),wall_min=a.wall_min.min())
print(json.dumps(result,indent=2))
(p/'verdict.json').write_text(json.dumps(result,indent=2)+'\n')
print(w[['ns','fluid_E','wall_E','fluid_nmin','fluid_under','cut_nmin','cut_under']].tail(8))

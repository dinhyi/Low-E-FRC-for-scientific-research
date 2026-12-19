"""Independent checks on retrieved results, not a long-time stability test."""
import numpy as np, pandas as pd,json
from pathlib import Path
base=Path(__file__).resolve().parents[1]
d=base/'results';log=base/'logs'
m=pd.read_csv(d/'metrics.csv')
trial=pd.read_csv(log/'pilot/metrics.csv')
modes=pd.read_csv(d/'modes.csv')
old=pd.read_csv(log/'pilot/modes.csv')
e=np.loadtxt(log/'extrema.txt')
c=np.loadtxt(log/'count.txt')
k=np.loadtxt(log/'energy.txt')
assert list(m.step)==[0,10] and len(c)==len(k)==len(e)==11
assert np.array_equal(c[:,0],np.arange(11)) and np.isclose(c[-1,1],5e-9,atol=1e-18)
init=json.loads((d/'stats.json').read_text())
assert np.all(c[:,2]==init['count']) and np.all(c[:,3]==init['count'])
assert np.all(np.isfinite(e)) and np.max(e[:,9])<1
assert m.faces.min()==416 and m.regular_cells.min()==1335040
assert np.isfinite(m.select_dtypes('number')).all().all()
check=dict(weight_rel_max=float(max(abs(c[:,4]/init['weight']-1))),
   energy_change_pct=100*(k[-1,2]/k[0,2]-1),Emax_Vm=e[:,5].max(),Bmax_T=e[:,9].max(),
   flux_error_pct=100*(m.flux_mWb[0]/97.57298858685-1),
   flux_change_pct=100*(m.flux_mWb[1]/m.flux_mWb[0]-1),
   max_change_n4_pct_points=abs(modes.n4_abs_pct-old.n4_abs_pct).max(),
   max_change_Epeak_Vm=abs(m.Emax-trial.Emax).max(),
   max_change_wallE_Vm=abs(m.Ewall-trial.Ewall).max(),
   max_change_flux_mWb=abs(m.flux_mWb-trial.flux_mWb).max())
assert check['weight_rel_max']<1.e-12 and abs(check['flux_error_pct'])<1
assert (m.Et_max==0).all() and (m.dBn_max==0).all() and m.deposit_diff.max()<1e-10
assert (m.under_regular==0).all() and (m.under_geometric_rim==0).all()
for col in ['Bmax_fluid','Bmax_all']:assert m[col].max()<1.
assert np.allclose(m.Emax,e[[0,-1],5],rtol=1e-9)
# Unsmoothed values test the plasma alone. The 50 mm stencil includes the conductor.
check['raw_change_n4_pct_points']=abs(modes.n4_abs_pct-old.n4_abs_pct)[modes.sigma_mm==0].max()
check['change_in_delta_n4_pct_points']=abs(modes.n4_delta_pct-old.n4_delta_pct).max()
assert check['raw_change_n4_pct_points']<1e-7 and check['change_in_delta_n4_pct_points']<1e-7
assert (log/'warp10.txt').read_text().count('5 accepted, 0 rejected')==20
kernel=json.loads((d/'continuation.json').read_text())
assert abs(check['max_change_n4_pct_points']-abs(kernel['final_smooth4_pct']-kernel['pilot_smooth4_pct']))<1e-8
assert 'AMReX (26.11) finalized' in (log/'warp10.txt').read_text()
print(json.dumps(check,indent=2))
(d/'check.json').write_text(json.dumps(check,indent=2)+'\n')

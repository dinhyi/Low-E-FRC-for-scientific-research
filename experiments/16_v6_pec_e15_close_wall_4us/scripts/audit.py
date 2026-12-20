"""Independent tests of the numerical evidence. Never submit jobs."""
from pathlib import Path
import pandas as pd,numpy as np,json
e=Path(__file__).resolve().parents[1];d=e/'results'
get=lambda k:pd.read_csv(d/(k+'.csv'))
a=get('equilibria')
c=a[a.N==160].set_index('case');f=a[a.N==320].set_index('case')
assert len(a)==10 and len(c)==len(f)==5
assert np.isfinite(a.select_dtypes('number')).all().all()
assert np.max(abs(a.period_m-a.Nz*.01))<1e-11 and min(a.half_period_m)>=.72
assert np.max(abs(a.zs_m-.60))<1e-9 and a.gs_residual_max.max()<1.e-7
assert (f.force_incl_edge<c.force_incl_edge).all() and f.force_incl_edge.max()<.02
assert f.force_bulk.max()<.002 and a.hall_10.max()<.10
assert abs(f.loc['ref15','rw_m']-.521894377364455)<1e-8
assert abs(f.loc['ref15','phi_mWb']-97.57298859)<1e-6
assert abs(c.rs_m-f.rs_m).max()<1e-5 and abs(c.rw_m-f.rw_m).max()<2e-5
z=get('lengths'); m=get('matched');b=get('radii'); g=get('seeds')
assert list(z.Nz[:177])==list(range(144,321))
assert z.filter(like='rs_').max().max()<.371 and z.filter(like='err_').max().max()<1e-10
assert (m.rw_m>.517).all() and np.max(abs(m.rs_m-.4))<1e-9
assert b.shape[0]==85 and b.rs_m.max()<.371 and (b.groupby('Nz').rs_m.diff().dropna()>0).all()
assert g.groupby(['Nz','rw_mm']).rs_m.apply(lambda v:v.max()-v.min()).max()<1e-8
inf=get('infinite');lim=inf[(inf.N==320)&(inf.case=='match')].iloc[0].rw_m
assert abs(lim-f.loc['match320','rw_m'])<1e-6
forced=get('forced_shape').query('N==160 and Nz==160')
assert forced[forced.rw_m<=.472].resid_inf.min()>.25
assert forced[forced.rw_m>.50].resid_inf.max()<1e-7
for name in ['flux','matching']:assert (e/'fig'/(name+'.png')).stat().st_size>20000
v=dict(numerical_checks='PASS',geometry_requirement='NOT_MET',simulation_eligible=False,
      jobs=[],limiting_wall_m=lim,wall_difference_from_max_requested_mm=(lim-.472)*1000,
      best_sampled_radius_at_upper_wall_m=f.loc['upper320','rs_m'],
      delta_rs_2d_mm=abs(c.rs_m-f.rs_m).max()*1000,delta_rw_2d_mm=abs(c.rw_m-f.rw_m).max()*1000)
(d/'audit.json').write_text(json.dumps(v,indent=2)+'\n')
print(v)

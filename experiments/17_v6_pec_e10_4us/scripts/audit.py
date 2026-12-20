"""Read-only cross-checks of the simulation evidence, except for the local audit record."""
from process import *
def main():
 info={}
 eq=pd.read_csv(d/'equilibrium.csv')
 assert len(eq)==2 and np.allclose(eq.E,1) and np.allclose(eq.rs_m,.4)
 assert eq.gs_residual_max.max()<1e-6 and eq.hall.max()<.1 and eq.force_incl_edge.iloc[-1]<.02
 assert abs(eq.phi_mWb.diff().iloc[-1])<.002
 wall=pd.read_csv(d/'boundary.csv')
 assert np.max(abs(wall.psi_Wb_per_rad-eq.psi_mean.iloc[-1]-eq.psi_cos.iloc[-1]*np.cos(np.pi*wall.z_m/.8)))<1e-10
 for mode,nt in [('gate',800),('long',8000)]:
  folder=d/mode
  v=json.loads((folder/'verdict.json').read_text())
  acc=(folder/'accounting.txt').read_text().strip().split('|')
  assert v['job']==acc[0] and acc[1:3]==['COMPLETED','0:0']
  assert v['steps']==nt and v['substeps']==10*nt and v['rejected']==0 and v['checks']['steps']
  assert v['checks']['particles'] and v['checks']['native']
  if mode=='gate':
   assert v['passed'];stop=acc[5]
   z=json.loads((folder/'native0.json').read_text())
   assert z['relative']<.005 and z['deposition_error_bg']<1e-10
   a=pd.read_csv(folder/'density.csv');assert len(a)==801 and a.under.max()==0 and np.isfinite(a).all().all()
  else:assert acc[4]>stop
  info[mode]=v['job']
  inp=(folder/'inputs').read_text()
  for k in ['amr.n_cell = 128 128 160','algo.particle_shape = 2','warpx.random_seed = 17','warpx.const_dt = 5.e-10','boundary.particle_eb = reflecting','eb2.cylinder_radius = 0.521894377364455','hybrid_pic_model.substeps = 10','hybrid_pic_model.plasma_hyper_resistivity(rho,B) = 0.','max_step = '+str(nt)]:
   assert k in inp.splitlines()
 for k in ['energy','count','extrema']:
  a,b=[np.loadtxt(d/m/(k+'.txt'))[:801,2:] for m in ['gate','long']]
  info[k+'_difference']=float(np.max(abs(a-b)/np.maximum(abs(a).max(axis=0),1e-30)))
  assert info[k+'_difference']<1e-6
 m=combine('modes');h=combine('hist');tr=combine('lines');rr=combine('refine')
 assert len(m)==90 and len(h)==15 and len(tr)==1920 and len(rr)==36
 assert m.groupby(['case','field','sigma']).size().eq(5).all()
 assert m[m.ns==0][['n1','n2','n3','n4','high']].eq(0).all().all()
 assert np.isfinite(m.select_dtypes('number')).all().all()
 assert (m.high**2+1e-11>=(m[['n3','n4','n5','n6']]**2).sum(axis=1)).all()
 gr=pd.read_csv(d/'growth.csv')
 np.testing.assert_allclose(gr[['gamma_per_us','gamma_tau']],rates(m)[['gamma_per_us','gamma_tau']],rtol=1e-9)
 assert np.allclose(gr.gamma_tau,gr.gamma_per_us*gr.case.map(cases))
 for c in cases:
  sub=h[h.case==c]
  assert list(sub.ns)==[0,1600,2400,3200,4000]
  assert sub.both10.iloc[0]==64
  assert np.allclose(sub.retain,sub.flux/sub.flux.iloc[0]*100)
  merged=layers().query('case==@c').groupby('ns').sum(numeric_only=True)
  for k in ['complete','both10','both15','both20']:assert (merged[k].values==sub[k].values).all()
  r=rr[(rr.case==c)&(rr.ns==4000)].set_index('ds')
  info[c+'_2mm_minus_0.5mm']={k:float(r.loc[2,k]-r.loc[.5,k]) for k in ['both10','both15','both20','median','p90']}
 assert abs(h.query('case=="Sphere"').flux.iloc[0]-z['phi_mWb'])<1e-7
 g=pd.read_csv(d/'contrasts.csv')
 assert np.allclose(g.change03to17+g.change17to15,g.change03to15,atol=1e-8)
 pol=pd.read_csv(d/'polarization.csv')
 assert len(pol)==54 and np.allclose(pol.fpsi+pol.fpar+pol.fphi,1)
 assert len(pd.read_csv(d/'legs.csv'))==648 and len(pd.read_csv(d/'near_wall.csv'))==5
 assert len(list(fig.glob('*.png')))>=9
 for file in fig.glob('*.png'):assert file.stat().st_size>20000
 for file in (base/'scripts').glob('*.py'):compile(file.read_text(encoding='utf8'),str(file),'exec')
 path=pd.read_csv(d/'path_lengths.csv',dtype={'u':str})
 for i in path.query('u=="all"').itertuples():
  ref=h[(h.case==i.case)&(h.ns==i.ns)].iloc[0]
  assert i.complete==ref.complete and i.total==64
 a=pd.read_csv(d/'endpoints.csv')
 b=pd.read_csv(d/'periodic_endpoints.csv')
 assert len(a)==len(b)==8 and a.status.eq('axial').all()
 assert b.status.eq('length_limit').sum()==4 and b.distance_mm.dropna().min()>20 and b.distance_mm.notna().sum()==4
 assert set(a.azimuth_deg)==set(tr[tr.distance_mm.isna()].azimuth_deg)
 assert all(json.loads((d/m/'verdict.json').read_text())['passed'] for m in ['gate','long'])
 assert np.allclose(pd.read_csv(d/'all_modes.csv').n4,m.n4)
 import re
 for nm in ['README.md','METHODS.md','TABLES.md']:
  for entry in re.findall(r'\]\(([^)]+)\)',(base/nm).read_text(encoding='utf8')):
   assert (base/entry).exists(), entry
 info['paths_checked']=len(path)
 info['audit']='PASS'
 (d/'audit.json').write_text(json.dumps(info,indent=2)+'\n')
 print(json.dumps(info,indent=2))
if __name__=='__main__':main()

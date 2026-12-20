"""Independent consistency tests, not a stability or causality test."""
from summarize import *
from scipy.constants import elementary_charge as q
from PIL import Image
import re,sys
def read(k):return pd.read_csv(out/(k+'.csv'))
def obj(f):return json.loads(f.read_text())
def check_run(stage):
    p=out/stage
    k=800 if stage=='gate' else 8000
    v=obj(p/'verdict.json'); a=obj(p/'loading.json')
    receipt=base/'logs'/(stage+'-receipt.txt')
    meta=obj(out/'verification.json')[stage]
    assert (meta['job'],meta['state'],meta['exit'])==(v['job'],'COMPLETED','0:0')
    if receipt.exists():
        assert v['job']+'|COMPLETED|0:0|' in receipt.read_text()
    assert v['steps']==k and v['accepted']==8*k and v['rejected']==0
    assert v['passed'] and v['charge_max']<2e-13 and v['charge_L2']<1e-14 and abs(v['flux_error_pct'])<.5
    assert len(a['blocks'])==8 and all(len(h)==64 for h in a['blocks'].values())
    assert a['force_L2']<.1 and a['TSC_max_rel']<2e-14 and abs(a['kinetic_eV']-750)<1e-6
    if k==800:
        z=obj(p/'zero.json')
        assert z['passed'] and z['steps']==0 and z['job']==v['job']
        assert abs(z['flux0_mWb']-v['flux0_mWb'])<1e-8
    else: assert a['blocks']==obj(out/'gate/loading.json')['blocks']
    for key,stride,j in [('count',1,2),('extrema',1,5),('energy',40,2),('rho_bounds',20 if k==800 else 1,3)]:
        t=np.loadtxt(p/(key+'.txt'))
        assert np.array_equal(t[:,0],np.arange(0,k+1,stride)) and np.isfinite(t).all()
        assert np.max(abs(t[:,1]-t[:,0]*5e-10))<1e-16
        if key=='count':
            assert (t[:,2:4]==393216000).all() and abs(t[:,4:6]/a['weight']-1).max()<1e-9
        if key=='extrema':assert t[:,j].max()==v['Emax']<5e5
        if key=='rho_bounds':assert t[:,j].min()/q>=1e20 and np.isclose(t[:,j].min()/q,v['min_density'])
        if key=='energy':assert abs((t[-1,j]/t[0,j]-1)*100-v['energy_pct'])<1e-10
    inputs=(p/'inputs').read_text()
    assert all(line in inputs for line in ('max_step = '+str(k),'amr.n_cell = 160 160 240','algo.particle_shape = 2','warpx.const_dt = 5.e-10','hybrid_pic_model.substeps = 8','warpx.random_seed = 17','plasma_hyper_resistivity(rho,B) = 1.e-9'))
    print(stage,v['job'],'PASS')
def verify():
    check_run('gate');check_run('long')
    assert max(max(v['relative_to_column_max']) for v in obj(out/'replication.json').values())<1e-10
    m,h,p,b,g,s,c=[read(k) for k in ['all_modes','all_history','returns','all_stepsizes','rates','overview','contrasts']]
    assert len(m)==120 and len(h)==20 and len(p)==100 and len(b)==48 and len(g)==672 and len(s)==4
    assert m.groupby(['case','sigma','field']).size().eq(5).all()
    assert np.isfinite(m.select_dtypes('number')).all().all()
    assert (m.query('ns==0')[['n1','n2','n3','n4','high']]==0).all().all()
    assert (m.high+1e-9>=np.sqrt((m[['n3','n4','n5','n6']]**2).sum(axis=1))).all()
    assert np.allclose(h.retain,100*h.flux/h.groupby('case').flux.transform('first'))
    assert abs(h.query('case=="Long" and ns==0').flux.iloc[0]/Hill(1.5).phi-1)<.005
    p=p.query('u=="all"').merge(h,on=['case','ns'])
    for j in ['complete','both10','both15','both20']:
        assert np.array_equal(p[j+'_x'],p[j+'_y'])
    for j in ['median','p90']:assert np.allclose(p[j],p[j+'_mm'])
    assert set(b.query('ns==4000').ds)=={.5,1,2,4}
    for x in g.query('window=="physical"').itertuples():
        a=m[(m.case==x.case)&(m.sigma==x.sigma)&(m.field==x.field)].set_index('ns')[x.component]
        assert abs(np.log(a.loc[4000]/a.loc[2400])*tau[x.case]/1.6-x.gamma_tau)<1e-8
    norm=g.query('window=="normalized"')
    assert norm.start_A.max()-norm.start_A.min()<1e-9 and norm.end_A.max()-norm.end_A.min()<1e-9
    assert np.allclose(c.Long-c.Hill,c.delta_periodic) and np.allclose(c.PEC-c.Sphere,c.delta_PEC)
    assert np.allclose(c.interaction,c.wall_E15-c.wall_E1)
    assert s.set_index('case').both10.to_dict().items()>={'Hill':54,'Sphere':41,'PEC':37}.items()
    a=read('polarization');l=read('legs')
    assert len(a)==54 and len(l)==648 and np.allclose(a.fpsi+a.fpar+a.fphi,1)
    assert (l.phase_deg.abs()<=180).all() and (l.amp_in>=0).all()
    for f in ['spectrum_B','spectrum_N','factorial','topology','polarization19']:
        with Image.open(base/'fig'/(f+'.png')) as pic:pic.verify()
    for link in re.findall(r'\]\(([^)]+)\)',(base/'README.md').read_text(encoding='utf8')):
        if '://' not in link: assert (base/link).exists(),link
    assert np.allclose(read('Long_refine').query("ns==4000 and ds<=2")[['both10','both15','both20']], [41,53,58])
    for f in (base/'scripts').glob('*.py'):compile(f.read_bytes(),str(f),'exec')
    for x in s.itertuples():
        text=(base/'README.md').read_text(encoding='utf8')
        assert f"{x.B4_4000:.3f}" in text and f"{x.gamma_tau_normalized:.4f}" in text and f"{x.retain:.3f}%" in text
    print('PASS | 2 jobs, zero + 800 + 8000 steps, 120 spectra, 4 cases, 2 primary windows, traces and polarizations')
if __name__=='__main__':
    if len(sys.argv)>1:check_run(sys.argv[1])
    else:verify()

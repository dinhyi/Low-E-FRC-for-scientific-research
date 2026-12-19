"""Cross-check stored evidence only. Separate data validation from physical success."""
import sys,re,json
from pathlib import Path
import numpy as np,pandas as pd
from process import combine,base,d,cases,rates,layers,fig
from subprocess import run
def main():
    info={}
    for mode,job,nt in [('gate',1465795,800),('long',1465863,8000)]:
        p=d/mode
        run([sys.executable,'-B',str(base/'scripts/assess.py'),mode],check=True,capture_output=True)
        v=json.loads((p/'verdict.json').read_text())
        assert v['steps']==nt and v['substeps']==10*nt and v['rejected']==0 and int(v['job'])==job
        if mode=='gate': assert v['passed']
        inp=(p/'inputs').read_text()
        for setting in ['amr.n_cell = 128 128 160','algo.particle_shape = 2','warpx.random_seed = 17','warpx.const_dt = 5.e-10','boundary.particle_eb = reflecting','eb2.cylinder_radius = 0.521894377364455','hybrid_pic_model.substeps = 10','hybrid_pic_model.plasma_hyper_resistivity(rho,B) = 0.','max_step = '+str(nt)]:
            assert setting in inp.splitlines()
        info[mode]=job
    def accounting(k):return (d/k/'accounting.txt').read_text().strip().split('|')
    assert accounting('gate')[5]<=accounting('long')[4]
    info['evolution_agreement']={}
    for key in ['energy','count','extrema']:
        a,b=[np.loadtxt(d/k/(key+'.txt'))[:801,2:] for k in ['gate','long']]
        diff=np.max(abs(b-a)/np.maximum(abs(a).max(axis=0),1e-30))
        info['evolution_agreement'][key]=float(diff)
        assert diff<1e-6
    A,B=[pd.read_csv(d/k/'wall.csv') for k in ['gate','long']]
    cols=['fluid_E','fluid_nmin','wall_E','wall_nmin','cut_nmin']
    wc=A[A.step%100==0][cols].values; wl=B.iloc[:9][cols].values
    info['wall_agreement']=float(np.max(abs(wl-wc)/np.maximum(abs(wc),1.)))
    assert info['wall_agreement']<1e-6
    clean=(base/'logs/cleanup.txt').read_text()
    disk=[int(i) for i in re.findall(r'scnet.hx:/mnt/public\s+\d+\s+\d+\s+(\d+)\s+\d+%',clean)]
    assert disk==[981467136,11628707840] and 'verified 3 executables unchanged' in clean
    info['free_increase_bytes']=disk[-1]-disk[0]
    assert '03_v5_tsc_4us' not in '\n'.join(i for i in clean.splitlines() if i.startswith('removed '))
    m=combine('modes');h=combine('hist');tr=combine('lines');rr=combine('refine')
    assert len(m)==60 and len(h)==10 and len(tr)==1280 and len(rr)==24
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
        assert abs(sub.flux.iloc[0]-(97.43 if c=='PEC' else 90.61))<.03
        assert sub.both10.iloc[0]==64
        assert np.allclose(sub.retain,sub.flux/sub.flux.iloc[0]*100)
        merged=layers().query('case==@c').groupby('ns').sum(numeric_only=True)
        for k in ['complete','both10','both15','both20']:assert (merged[k].values==sub[k].values).all()
        r=rr[(rr.case==c)&(rr.ns==4000)].set_index('ds')
        info[c+'_refinement_2mm_vs_half_mm']={k:float(r.loc[2,k]-r.loc[.5,k]) for k in ['both10','both15','both20','median','p90']}
    ctrl=pd.read_csv(d/'hill_check.csv')
    assert ctrl.delta10.abs().max()==ctrl.delta20.abs().max()==0 and ctrl.phi_error_mWb.abs().max()<.01
    proj=pd.read_csv(d/'polarization.csv')
    assert len(proj)==54 and np.allclose(proj.fpsi+proj.fpar+proj.fphi,1)
    assert len(pd.read_csv(d/'legs.csv'))==648 and len(pd.read_csv(d/'near_wall.csv'))==5
    assert len(list(fig.glob('*.png')))>=6
    for p in fig.glob('*.png'):assert p.stat().st_size>20000
    for case in cases:
        vals=h[h.case==case]
        flux=pd.read_csv(d/(case+'_disk.csv')).cubic_flux_mWb
        assert len(flux)==5 and abs(100*flux.iloc[-1]/flux.iloc[0]-vals.retain.iloc[-1])<.025
    assert len(pd.read_csv(d/'path_lengths.csv'))==50
    for md in ['README.md','METHODS.md']:
        for k in re.findall(r'\]\(([^)]+)\)',(base/md).read_text(encoding='utf8')):
            assert (base/k).is_file(),k
    for file in (base/'scripts').glob('*.py'):compile(file.read_text(encoding='utf8'),str(file),'exec')
    info['audit']='PASS'
    (d/'audit.json').write_text(json.dumps(info,indent=2)+'\n')
    print(json.dumps(info,indent=2))
if __name__=='__main__':main()

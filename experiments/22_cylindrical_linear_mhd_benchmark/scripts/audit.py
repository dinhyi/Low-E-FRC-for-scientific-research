"""Read back delivered artifacts, check invariants and compute comparison grades."""
import json
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse.linalg import norm
from fem import OUT, Mode, Grid
from compare import geometry, interpolator, check_input
import equilibria

def read(name):
    return pd.read_csv(OUT/(name+'.csv'),float_precision='round_trip')
def match(x,y,t=1e-9):
    np.testing.assert_allclose(x,y,atol=t,rtol=t)

def audit_m1():
    d = read('guide')
    assert len(d)==12 and d.negatives.max()==0 and d.lambda_min.min()>-1e-9
    assert d.rel_error.max()<.01 and d.projected_power.min()>.95
    m = read('m1')
    assert len(m)==55 and m.normal_error.max()<1e-11
    grid = m.query('name=="Hill" and q==6').sort_values('nr')
    assert grid.nr.tolist()==[12,20,32] and abs(grid.gamma_Z.iloc[-1]/grid.gamma_Z.iloc[-2]-1)<.03
    assert abs(grid.gamma_Z.iloc[-1]-1)<.3
    for (_,n,p),q in m[m.name=='Sphere'].groupby(['nr','n','parity']):
        rates = q.sort_values('rc').gamma_Z.to_numpy()
        assert len(rates)==5
        if n==1:
            assert rates[0]/rates[-1]<.6
        else:
            assert max(abs(rates/rates[-1]-1))<.1
    ivp = json.loads((OUT/'ivp.json').read_text())
    with np.load(OUT/'ivp.npz') as data:
        for key,d in [('',ivp),('q8_',ivp['q8'])]:
            for j,prefix in enumerate(('base','fine')):
                times = data[key+prefix+'_time_tau']
                y = np.log(data[key+prefix+'_velocity_norm'])
                for fit in d['runs'][j]['fits']:
                    sel = (times>=fit['start_tau'])&(times<=fit['stop_tau'])
                    slope = np.polyfit(times[sel],y[sel],1)[0]
                    match(slope,fit['gamma_tau'])
            eig = m[(m.name=='Hill')&(m.q==d['order'])]
            match(slope/d['tau_s'],d['gamma_ivp'])
            assert abs(slope/eig.gamma_tau.item()-1)<.02 and d['velocity_overlap']>.99
            assert max(d['dt_rel'],d['window_rel'])<.001
    b = read('balance')
    assert len(b)==6 and b.Jp_outside_max_A_m2.max()==0
    assert b.JcrossB_vs_gradp_rel.max()<2e-7 and b.Jres_off5mm_over_Jp.max()<.002

def audit_modes():
    main,mesh,sens,m1,second = map(read,['metrics','mesh','sensitivity','m1','secondary'])
    assert len(main)==80 and len(mesh)==120 and len(sens)==216
    k = ['name','n','parity']
    keys = set(product(('A18','Hill','Smooth','Tube','Large'),range(1,5),('even','odd')))
    for _,d in main.groupby('closure'):
        assert set(d[k].itertuples(index=False,name=None))==keys
    assert set(main.closure)=={'eff','std'}
    for _,d in mesh.groupby(mesh.file.str.split('/').str[1]):
        assert set(d[k].itertuples(index=False,name=None))==keys
    for (name,n,p),s in sens.groupby(k):
        assert set(zip(s.bg,s.rc.round(6)))==set(product([.1,.05,.02],[.521894] if name=='Tube' else [.8,1.]))
    baseline = sens[(sens.bg==.1)&(sens.rc<.9)].sort_values(k)
    match(baseline.gamma_tau,mesh[mesh.file.str.startswith('mesh/m24/')].sort_values(k).gamma_tau)
    allm = pd.concat([main,mesh,sens,m1],ignore_index=True)
    assert allm.file.is_unique
    match(allm.lambda0,allm.rayleigh)
    match(allm.lambda0,allm.sum_energy)
    match(allm.gamma_tau,np.sqrt(np.maximum(0.,-allm.lambda0)))
    assert (allm['shift']<allm.lambda0).all()
    assert allm.w_asym.max()<1e-12 and allm.k_asym.max()<1e-12
    assert allm.residual.max()<1e-7
    match(main.lambda0,main.curl_energy)
    match(main.lambda0,main.magnetic_bending+main.magnetic_compression+main.gas_compression+
          main.pressure_curvature+main.curvature_remainder)
    active = main[main.branch=='growing']
    assert len(active)==78 and max(abs(active.curvature_remainder/active.lambda0))<.02
    match(active.fpsi+active.fpar+active.fphi,1.)
    match(main.kin_r+main.kin_z+main.kin_phi,1.)
    assert read('legs').groupby('file').size().eq(4).all()
    for i in (20,40,60,80):
        assert main.loc[main.parity=='odd',f'phase{i}'].isna().all()
    for row in pd.concat([allm,second],ignore_index=True).itertuples():
        m = Mode(OUT/row.file)
        assert m.name==row.name and m.n==row.n and m.parity==row.parity
        assert np.all(np.isfinite(m.x))
        match(m.ev[0],row.lambda0 if pd.isna(row.lambda_second) else row.lambda_second)
        match(m.gamma,row.gamma)
        if row.closure in ('std','eff'):
            match(m.G,5/3 if row.closure=='std' else 14/9)
            match([m.rc,m.L,m.bg,m.nr,m.nz,m.q],[row.rc,row.L,row.bg,row.nr,row.nz,row.q])
        if m.n==1:
            match(m.x[0,:,0],m.x[0,:,1],0)
            match(m.x[0,:,2],0,0)
        else:
            match(m.x[0],0,0)
        match(m.x[-1,:,0],0,0)
        sym = 2 if m.parity=='even' else slice(2)
        match(m.x[:,0,sym],0,0)
        match(m.x[:,-1,sym if m.eq.periodic else slice(None)],0,0)
        if row.file.startswith(('modes/','second/')):
            g = Grid(m.eq,m.nr,m.nz,m.q,m.rc).assemble(m.n,m.parity,m.G)
            v = np.zeros(g.K.shape[0]+1)
            v[g.k] = m.x
            v = v[:-1]
            match(v@(g.K@v),1.)
            match(v@(g.W@v),m.ev[0])
            assert norm(g.W-g.W.T)/norm(g.W)<1e-12
            assert np.linalg.norm(g.W@v-m.ev[0]*(g.K@v))/np.linalg.norm(g.K@v)<1e-7
    return dict(modes=len(allm)+len(second),max_W_asym=allm.w_asym.max(),max_K_asym=allm.k_asym.max(),
                max_residual=allm.residual.max(),max_curvature_fraction=max(abs(active.curvature_remainder/active.lambda0)))

def audit_overlap():
    o,f,s = map(read,['overlap','overlap_fine','overlap_second'])
    assert len(o)==len(f)==44 and read('inertia').has_second.sum()==len(read('secondary'))
    keys = ['name','n','parity','ns','sigma']
    assert o[keys].equals(f[keys]) and not o.duplicated(keys).any()
    match(o.groupby(['name','n','ns','sigma']).pic_parity_B.sum(),1)
    assert max(abs(o.overlap_B-f.overlap_B))<.05
    full = pd.concat([o.assign(rank_id=1),s.assign(rank_id=2)])
    rows = []
    for file,group in full.groupby('file'):
        first = group.iloc[0]
        n,tag = first.n,first['name']
        r,z = geometry(equilibria.get(tag))[:2]
        report = dict(name=tag,n=n,parity=first.parity,rank_id=first.rank_id,file=file)
        with np.load(check_input(tag)) as pic, np.load(OUT/'projections'/Path(file).name) as proj:
            for w in (50,25):
                subset = group[group.sigma==w].sort_values('ns')
                model = interpolator(proj[f'w{w}'])(r,z)
                rms = []
                for row in subset.itertuples():
                    data = interpolator(pic[f'n{n}_t{row.ns}_w{w}'][[0,1,2,4]])(r,z)
                    for ref,test,measured in [(model[:3],data[:3],row.overlap_B),
                                              (r*model[3],r*data[3],row.overlap_X)]:
                        x,y = (a*np.sqrt(r) for a in (ref,test))
                        match(abs(np.vdot(x,y))/np.sqrt(np.vdot(x,x).real*np.vdot(y,y).real),measured)
                    rms.append(np.sqrt(np.sum(abs(data[:3])**2*r)/r.sum()))
                slope = np.log(rms[-1]/rms[0])/((subset.ns.iloc[-1]-subset.ns.iloc[0])*1e-9)
                match(slope,row.gamma_pic)
                match(row.ratio,row.gamma/slope)
                report.update({f'{col}_{w}':getattr(row,col) for col in
                               ('overlap_B','overlap_X','ratio','gamma_pic','pic_parity_B')})
        B = min(report[f'overlap_B_{w}'] for w in (25,50))
        err = max(abs(report[f'ratio_{w}']-1) for w in (25,50))
        report['grade'] = 'A' if B>=.9 and err<=.25 else 'B' if B>=.7 and err<=.5 else 'C'
        rows.append(report)
    pd.DataFrame(rows).to_csv(OUT/'comparison.csv',index=False)
    return dict(primary_pairs=len(o),secondary_pairs=len(s),max_delta_B_mesh=max(abs(o.overlap_B-f.overlap_B)))

if __name__=='__main__':
    audit_m1()
    stats = {**audit_modes(),**audit_overlap()}
    from PIL import Image
    figures = list((OUT.parent/'fig').glob('*.png'))
    assert len(figures)>=4
    for path in figures:
        with Image.open(path) as im:
            assert im.width>=1500 and im.height>=800
            im.verify()
    result = json.dumps(dict(status='PASS',figures=len(figures),**stats),indent=2)
    (OUT/'audit.json').write_text(result+'\n')
    print(result)

"""Offline validation and comparison with experiments 03 and 22."""
from pathlib import Path
import sys,json,hashlib
sys.dont_write_bytecode=True
import numpy as np
from numpy.linalg import norm
E=Path(__file__).resolve().parents[1]
R=E/'results'
M=E.parent/'22_cylindrical_linear_mhd_benchmark'
sys.path.insert(0,str(M/'scripts'))
import fem,compare as proj

def audit(table,compare,fit,checks):
    base=np.load(R/'C0.npz')
    packs=[np.load(R/f'C{i}/modes.npz') for i in range(1,5)]
    stats=[];models={};angles=[];refs=[];mhd=[];response={};summary=[];tracking=[]
    assert hashlib.sha256((R/'C0.npz').read_bytes()).hexdigest() in (R/'receipts.txt').read_text()
    gate=json.loads((R/'gate.json').read_text())
    assert [x['case'] for x in gate]==[0,1,3]
    assert abs(gate[1]['K']/gate[2]['K']-1)<.001
    for g in gate:
        assert max(g['errors'].values())<1e-12 and abs(g['weight_error'])<1e-12 and abs(g['phase_error'])<.5
        assert g['shape']==[100,100,2]
        if g['eps']: assert abs(g['rms']/(g['eps']*.4/1.135275293147e-6)-1)<.001
    for i,p in enumerate(packs,1):
        root=R/f'C{i}'
        job=str(1498960+i)
        meta=json.loads((root/'stats.json').read_text())
        assert meta['job']==job and int(meta['case'])==i
        line=next(l for l in (R/'receipts.txt').read_text().splitlines() if l.startswith(job))
        assert line.split()[1::2]==['COMPLETED','0:0']
        settings=dict(l.split(' = ') for l in (root/'inputs').read_text().splitlines() if l.startswith('phase21.'))
        assert float(settings['phase21.epsilon'])==.002 and float(settings['phase21.angle'])==(22.5 if i>2 else 0) and int(settings['phase21.polarity'])==(-1)**(i+1)
        assert '((30,30,79) (129,129,80)' in (root/'mid_header').read_text()
        def series(key,stride):
            a=np.loadtxt(root/'reducedfiles'/(key+'.txt'))
            assert np.isfinite(a).all() and np.array_equal(a[:,0],np.arange(0,4801,stride))
            return a
        ex=series('extrema',1);count=series('count',1)
        ni=series('rho_bounds',20)[:,3]/1.602176634e-19
        ke=series('energy',40)[:,3]
        assert (count[:,2:4]==262144000).all()
        drift=np.max(abs(count[:,4:6]/count[0,4:6]-1))
        assert drift<1e-12
        stats.append(dict(case=i,job=job,elapsed=line.split()[2],Emax_Vm=max(ex[:,5]),nmin=min(ni),below_floor_samples=sum(ni<1e20),energy_pct=100*(ke[-1]/ke[0]-1),weight_drift=drift))
        for k in ('r','mid_z','fields_z'): np.testing.assert_allclose(p[k],base[k],atol=1e-12)
    table('stability.csv',stats)
    for tag in ['std','eff']:
        mode=fem.Mode(M/f'results/modes/Hill_4_even_{tag}.npz')
        assert mode.n==4 and mode.parity=='even'
        models[tag]=(mode.gamma*1e-6,proj.reduce_model(mode,(0,25,50)))
    np.testing.assert_allclose(proj.R[:80:2],base['r'])
    np.testing.assert_allclose(proj.Z[6:-6],base['fields_z'])
    for key in ['fields50','fields25','fields0','mid0']:
        thin=key=='mid0'
        w=0 if thin else int(key[6:])
        r=base['r'];z=base['mid_z' if thin else 'fields_z']
        wt=np.sqrt(r*(r*r+z[:,None]**2<=.16))
        times=np.arange(49 if thin else 7)*(.05 if thin else .4)
        common=[0,32,48] if thin else [0,4,6]
        A=np.stack([p[key] for p in packs])
        assert A.shape==(4,len(times),4 if thin else 7,len(z),40,8) and np.isfinite(A).all()
        for field,sl in [('B',slice(1,4)),('rho',slice(0,1))]:
            x=A[:,:,sl].astype(complex)
            x=(x-x[:,:1])*wt[...,None]
            ref=base[key][:,sl,...,3].astype(complex)
            ref=(ref-ref[:1])*wt
            y=(x[::2]-x[1::2])/.004
            response[key+'_'+field]=y[...,3].astype('complex64')
            for j,t in enumerate(times):
                c,b=y[:,j,...,3]
                ov,ang,err=compare(c,b)
                noise=np.sqrt(np.mean([norm(y[i,j,...,a])**2 for i in (0,1) for a in (2,4,5,6)]))
                if j:
                    angles.append(dict(key=key,field=field,t=t,angle=ang,overlap=ov,fixed_overlap=np.vdot(c,1j*b).real/(norm(c)*norm(b)),snr=min(norm(c),norm(b))/max(noise,1e-99),err=err))
                if j in common:
                    q=ref[common.index(j)]
                    for k,label in enumerate(['C','S']):
                        u,v=x[2*k:2*k+2,j,...,3]
                        a,d=u-q,v-q
                        nl=norm((a+d)/2)
                        refs.append(dict(key=key,field=field,t=t,pair=label,base=norm(q),plus=norm(u),minus=norm(v),plus_minus_base=norm(a),minus_minus_base=norm(d),nonlinear=nl,nl_ratio=nl/norm((a-d)/2) if j else np.nan,opposite_overlap=compare(a,-d)[0],base_projection=np.vdot(q,(a-d)/2).real/(norm(q)*norm((a-d)/2)) if j else np.nan))
                if j:
                    for direction,h in enumerate((c,b)):
                        anchor=y[direction,8 if thin else 1,...,3]
                        prior=y[direction,j-1,...,3]
                        tracking.append(dict(key=key,field=field,t=t,pair='CS'[direction],
                            angle_from_04_deg=-np.angle(np.vdot(anchor,h),deg=True)/4,
                            anchor_overlap=compare(anchor,h)[0],interval_gamma=np.log(norm(h)/norm(prior))/times[1] if j>1 else np.nan))
                if not thin and j and field=='B':
                    for tag,(g,model) in models.items():
                        m=model[w][:3,6:-6,:80:2]*wt
                        for label,h in [('C',c),('S',b)]:
                            ol=compare(m,h)[0]
                            mhd.append(dict(key=key,t=t,model=tag,pair=label,mhd_gamma=g,overlap=ol,projected=ol*norm(h),gamma_ratio=checks[key][label][0]/g))
            a=[row for row in angles if row['key']==key and row['field']==field and row['t']>=.3999]
            fc,fs=[fit(times[1 if not thin else 8:],np.array([norm(h) for h in arr[1 if not thin else 8:,...,3]])) for arr in y]
            gap=abs(fc[0]-fs[0])/max(fc[0],fs[0])
            lo=min(k['angle'] for k in a);hi=max(k['angle'] for k in a)
            summary.append(dict(key=key,field=field,gC=fc[0],gS=fs[0],gap=gap,r2C=fc[1],r2S=fs[1],efC=fc[2],efS=fs[2],min_snr=min(k['snr'] for k in a),angle_min=lo,angle_max=hi,min_overlap=min(k['overlap'] for k in a),min_fixed=min(k['fixed_overlap'] for k in a)))
    for file,rows in [('tracking.csv',tracking),('reference.csv',refs),('mhd.csv',mhd),('phase.csv',angles),('summary.csv',summary)]:table(file,rows)
    np.savez_compressed(R/'weighted_response.npz',r=base['r'],z=base['fields_z'],mid_z=base['mid_z'],**response)
    main=checks['fields50']
    safe=all(x['Emax_Vm']<5e5 and x['below_floor_samples']==0 for x in stats)
    verdict=dict(integrity=True,stability=bool(safe),primary_magnetic=bool(safe and main['signal'] and main['growth'] and main['phase']),half_amplitude='not tested')
    (R/'verdict.json').write_text(json.dumps(verdict,indent=2))
    print(verdict)

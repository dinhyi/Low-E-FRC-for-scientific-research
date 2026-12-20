"""Independent archive validation. PASS means the measurements are complete, not stable."""
from process import *
import re,hashlib
from PIL import Image

def audit():
 v=obj('verdict')
 assert v['job']=='1479898' and v['steps']==16000 and v['accepted']==128000 and not v['rejected']
 assert v['frames']==[8000,10000,12000,14000,16000]
 assert v['job']+'|COMPLETED|0:0|' in (r/'receipt.txt').read_text()
 assert obj('loading')['blocks']==json.loads((ref/'long/loading.json').read_text())['blocks']
 assert (r/'inputs').read_bytes()==(base/'scripts/inputs').read_bytes()
 a=load('extrema');b=load('rho_bounds');c=load('count');k=load('energy')
 for x in (a,b,c,k):
    assert np.isfinite(x).all() and np.array_equal(x[:,0],np.arange(0,16001,40 if x is k else 1))
    assert abs(x[:,1]-x[:,0]*.5e-9).max()<1e-16
 assert v['Emax']==a[:,5].max() and v['over_steps']==(a[:,5]>5e5).sum()
 assert abs(v['nmin']/(b[:,3].min()/1.602176634e-19)-1)<1e-12 and v['low_steps']==(b[:,3]<16.02176634).sum()
 assert abs(v['energy_pct']-100*(k[-1,2]/k[0,2]-1))<1e-8
 assert (c[:,2:4]==393216000).all() and abs(c[:,4:6]/obj('loading')['weight']-1).max()<1e-9
 print('Slurm, initial blocks, 16000 steps, 128000 substeps and online diagnostics PASS')
 raw=read('overlap3d').set_index('field')
 assert len(raw)==9 and raw.drop('divB').relative_L2.max()<.001 and raw.loc['divB','rms']<1e-7
 assert read('reproduce').relative_to_max.max()<.01
 h=read('history'); m=read('Life_modes')
 assert list(h.ns)==order and len(m)==54 and m.groupby(['field','sigma']).size().eq(9).all()
 assert np.isfinite(m.select_dtypes('number')).all().all()
 assert (m.high**2+1e-9>=(m[['n3','n4','n5','n6']]**2).sum(axis=1)).all()
 assert (h.n_low==h.core_low+h.edge_low+h.shell_low).all() and (h.E_high==h.core_high+h.edge_high+h.shell_high).all()
 assert np.allclose(h.retain,100*h.flux/h.flux.iloc[0])
 assert np.allclose(h.E_25,(h.Xplus_25_m-h.Xminus_25_m)/(2*h.rs_m),equal_nan=True)
 for (field,mm),part in m.groupby(['field','sigma']):
    assert list(part.ns)==order
    for comp in ['n1','n2','n3','n4','high']:
        col=field+str(mm)+'_'+comp
        assert np.allclose(part[comp],h[col])
        rates=read('rates').query('field==@field and sigma==@mm and component==@comp')
        assert np.allclose(np.log(h[col].values[2:]/h[col].values[1:-1]),rates.gamma_per_us*(rates.end_us-rates.start_us))
 print('4 us reproduction, 9 snapshots, 54 spectra, 210 growth intervals PASS')
 lines=read('Life_lines')
 assert len(lines)==1152
 for t,x in lines.groupby('ns'):
    z=x.pivot(index=['azimuth_deg','flux_level'],columns='direction',values='distance_mm')
    f=h[h.ns==t].iloc[0];assert z.shape==(64,2)
    y=z.fillna(np.inf).max(axis=1)
    assert np.isfinite(y).sum()==f.complete and f.complete+f.missing==64
    for j in [10,15,20]:assert (y<=j).sum()==f['both'+str(j)]
    ok=y[np.isfinite(y)]
    if len(ok):
        assert np.allclose(np.percentile(ok,[50,90]),[f.med_mm,f.p90_mm])
    steps=read('Life_refine').query('ns==@t')
    assert set(steps.ds)==({1.,2.,4.} if t<4000 else {.5,1.,2.,4.})
    assert (steps.query('ds==2').iloc[0][['both10','both15','both20','complete']]==f[['both10','both15','both20','complete']]).all()
 assert len(read('crossings'))==9
 for z in read('crossings').itertuples():
    y=100-h.retain if z.signal=='flux_loss' else h['B'+z.signal.split('_')[1]+'_n4']
    idx=np.where(y>=z.threshold_pct)[0]
    assert len(idx)==z.hits
    if not len(idx):continue
    i=idx[0]
    assert h.ns[i-1]/1000==z.last_below_us<z.estimate_us<=z.first_observed_us==h.ns[i]/1000
    f=(z.estimate_us-z.last_below_us)/(z.first_observed_us-z.last_below_us)
    est=y[i-1]**(1-f)*y[i]**f if z.method=='log' else y[i-1]*(1-f)+y[i]*f
    assert abs(est-z.threshold_pct)<1e-7
 z=read('extended')
 assert len(z)==12
 for (t,ds),a0 in z.groupby(['ns','ds_mm']):
    assert list(a0.limit_m)==[4,8,12] and a0.both.is_monotonic_increasing
    src=read('Life_refine').query('ns==@t and ds==@ds').iloc[0]
    assert a0.both.iloc[0]==src.complete
    for j in [10,15,20]:assert (a0['within'+str(j)]==src['both'+str(j)]).all()
 epi=read('episodes')
 assert epi.samples.sum()==v['over_steps'] and epi.first_us.min()==a[a[:,5]>5e5,0].min()/2000
 assert read('bins_100ns').E_count.sum()==v['over_steps']
 assert len(read('rates'))==210
 print('64 starts in both directions, step-size checks and threshold brackets PASS')
 for n in ['window','spectrum','health']:
    with Image.open(base/'fig'/(n+'.png')) as pic:pic.verify()
 for p in ('README.md','METHODS.md'):
    for link in re.findall(r'\]\(([^)]+)\)',(base/p).read_text(encoding='utf8')):
        assert (base/link).exists(),link
 print('PASS | Experiment 20 archive')
if __name__=='__main__':audit()

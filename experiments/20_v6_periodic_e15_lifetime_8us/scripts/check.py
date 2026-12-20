import re,json,numpy as np
from pathlib import Path
def check(d):
 s=(d/'warpx.log').read_text(errors='replace')
 half=re.findall(r'B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected substeps',s)
 assert 'HIP initialized with 8 devices.' in s and 'particles=393216000' in s and 'finalized' in s
 assert 'Unused ParmParse Variables:' not in s and 'amrex::Abort' not in s
 assert len({(d/f'device.{i}.txt').read_text().strip() for i in range(8)})==8
 assert len(half)==32000 and all(x==(('1st','2nd')[i%2],'4','0') for i,x in enumerate(half))
 frames=sorted(int(x.name[4:]) for x in (d/'fields').glob('step*') if (x/'Header').exists())
 assert all(i in frames for i in range(8000,16001,2000))
 def tab(k):
    t=np.loadtxt(d/'diags/reducedfiles'/(k+'.txt'))
    assert np.isfinite(t).all() and np.array_equal(t[:,0],np.arange(0,16001,40 if k=='energy' else 1))
    return t
 c,m,b,h=map(tab,['count','extrema','rho_bounds','energy'])
 weight=json.loads((d/'loading.json').read_text())['weight']
 v=dict(job=d.name[4:],steps=16000,accepted=4*len(half),rejected=0,frames=frames,count_min=int(c[:,2:4].min()),count_max=int(c[:,2:4].max()),
        weight_err=float(abs(c[:,4:6]/weight-1).max()),Emax=float(m[:,5].max()),Epeak_us=float(m[m[:,5].argmax(),0]/2000),
        Bmax=float(m[:,9].max()),nmin=float(b[:,3].min()/1.602176634e-19),low_steps=int((b[:,3]<16.02176634).sum()),
        over_steps=int((m[:,5]>5e5).sum()),energy_pct=100*(h[-1,2]/h[0,2]-1))
 (d/'verdict.json').write_text(json.dumps(v,indent=2))
 print(v)
if __name__=='__main__':check(Path.cwd())

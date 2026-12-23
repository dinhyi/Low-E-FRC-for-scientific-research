from pathlib import Path
import numpy as np, tarfile,hashlib,json,sys
e=Path(__file__).resolve().parents[1]
for c in sys.argv[1:]:
    j=(e/f'C{c}.id').read_text().strip().split(';')[0]
    root=e/('job-'+j)
    assert (root/'DONE').exists()
    d=root/('C'+c)
    stats={}
    for key in ['extrema','count','energy','rho_bounds']:
        a=np.loadtxt(d/'reducedfiles'/(key+'.txt'),ndmin=2)
        assert a[0,0]==0 and a[-1,0]==4800 and np.isfinite(a).all()
        if key=='count':
            assert np.all(a[:,2:4]==262144000)
            stats['weight']=float(max(abs(a[:,4]/a[0,4]-1)))
        if key=='extrema':
            assert len(a)==4801
            stats['Emax']=float(max(a[:,5]))
        if key=='energy':stats['energy_change']=float(a[-1,-1]/a[0,-1]-1)
        if key=='rho_bounds':stats['nmin']=float(min(a[:,3])/1.602176634e-19)
    log=(d/'warpx.log').read_text(errors='replace')
    stats.update(job=j,case=c)
    (d/'stats.json').write_text(json.dumps(stats,indent=2))
    (d/'tail.txt').write_text('\n'.join(log.splitlines()[-50:]))
    pack=e/f'C{c}.tar.gz'
    with tarfile.open(pack,'w:gz') as f:
        for path in ['modes.npz','stats.json','inputs','mid_header','audit.json','tail.txt','reducedfiles']:
            f.add(d/path,arcname=path)
    print(pack.name,pack.stat().st_size,hashlib.sha256(pack.read_bytes()).hexdigest(),stats)

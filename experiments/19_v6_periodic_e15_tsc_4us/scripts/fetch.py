"""Fetch only listed small diagnostics. No raw fields or credentials."""
import remote19 as r,sys,tarfile,hashlib
from pathlib import Path
mode,job=sys.argv[1:]
assert mode in ('gate','long','post') and job.isdigit()
d=r.exp/'results'
if mode=='post':
    prefix='compare/'
    names=['Long_'+k+'.csv' for k in ('hist','lines','modes','refine')]+['legs.csv','polarization.csv']
else:
    prefix='job-'+job+'/'
    k='800' if mode=='gate' else '8000'
    names=['loading.json',k+'/verdict.json',k+'/inputs']+([ '0/verdict.json'] if mode=='gate' else [])+[k+'/diags/reducedfiles/'+s+'.txt' for s in ['energy','rho_bounds','count','extrema']]
    d=d/mode
    d.mkdir(exist_ok=True)
fname=mode+job+'.tgz'
s=r.call(f'set -e; sacct -X -j {job} -P -n --format=JobID,State,ExitCode,Elapsed,Start,End; cd "$e"; tar czf {fname} -C {prefix} '+' '.join(names)+f'; sha256sum {fname}; df -PB1 .',mode+'-receipt.txt')
assert job+'|COMPLETED|0:0|' in s
p=r.get([fname])/fname
assert hashlib.sha256(p.read_bytes()).hexdigest() in s
with tarfile.open(p) as t:
    assert sorted(t.getnames())==sorted(names)
    for f in names:
        path=d/('zero.json' if f=='0/verdict.json' else Path(f).name)
        path.write_bytes(t.extractfile(f).read())

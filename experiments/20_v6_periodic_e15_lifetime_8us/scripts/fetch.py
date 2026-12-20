"""Download a white list of compact diagnostics and check every byte."""
import remote20 as r,sys,tarfile,hashlib
from pathlib import Path
job=sys.argv[1];assert job.isdigit()
out=r.exp/'results'
files=['job-'+job+'/'+k for k in ('loading.json','verdict.json','inputs')]+['job-'+job+'/diags/reducedfiles/'+k+'.txt' for k in ('energy','count','rho_bounds','extrema')]+['compare/'+k+'.csv' for k in ('Life_hist','Life_modes','Life_lines','Life_refine','overlap3d','shape')]
name='tables-'+job+'.tgz'
s=r.call(f'set -e; sacct -X -j {job} -nP -o JobID,State,ExitCode,Elapsed,Start,End; cd "$e"; test -f compare/DONE; tar czf {name} '+' '.join(files)+f'; sha256sum {name}; df -PB1 .','receipt.txt')
assert job+'|COMPLETED|0:0|' in s
(out/'receipt.txt').write_bytes((r.exp/'logs/receipt.txt').read_bytes())
p=r.get([name])/name
assert hashlib.sha256(p.read_bytes()).hexdigest() in s
with tarfile.open(p) as ar:
    assert sorted(ar.getnames())==sorted(files)
    for f in files:(out/Path(f).name).write_bytes(ar.extractfile(f).read())

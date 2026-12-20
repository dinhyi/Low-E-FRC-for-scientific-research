"""Archive small diagnostics only. No raw dumps."""
from remote18 import *
import tarfile
mode=sys.argv[1]
assert mode in ['gate','long']
id=sys.argv[2]
assert id.isdecimal()
dest=exp/'results'/mode;dest.mkdir(exist_ok=True)
call(f"""set -eu; cd $e/job-{id}
sacct -nPX -j {id} -o JobID,State,ExitCode,Elapsed,Start,End > accounting.txt
grep -F '{id}|COMPLETED|0:0|' accounting.txt
tar czf reduced.tgz active.csv native*.json {"density.csv zero.log" if mode=="gate" else ""} wall.csv stats.json inputs accounting.txt exit diags/reducedfiles/*.txt warpx.log
df -PB1 "$HOME"
sha256sum reduced.tgz""",mode+'-transfer.txt')
p=get(['job-'+id+'/reduced.tgz'])/'reduced.tgz'
import hashlib
assert hashlib.sha256(p.read_bytes()).hexdigest() in (exp/'logs'/(mode+'-transfer.txt')).read_text()
with tarfile.open(p) as tf:
    for f in tf:
        name=Path(f.name).name
        assert f.isfile() and name.isascii() and ':' not in name and f.size<15e6
        (dest/name.replace('warpx.log','steps.txt')).write_bytes(tf.extractfile(f).read())

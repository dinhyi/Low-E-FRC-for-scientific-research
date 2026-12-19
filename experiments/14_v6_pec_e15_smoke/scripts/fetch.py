"""Retrieve only small, explicitly named results."""
from remote14 import *
import tarfile
job=sys.argv[1]
assert job.isdecimal()
f='job-'+job
call(f"""set -eu;cd $e/{f}
tar czf compact.tgz summary/*.csv stats.json 10/diags/reducedfiles/*.txt 10/inputs warp0.log warp10.log ../slurm-{job}.out
ls -l compact.tgz""")
archive=get([f+'/compact.tgz'])/'compact.tgz'
with tarfile.open(archive) as tf:
    for m in tf:
        name=Path(m.name).name
        assert m.isfile() and name.isascii() and ':' not in name and m.size<2e6 and (name=='inputs' or Path(name).suffix in ['.csv','.json','.txt','.log','.out'])
        dest='results' if name.endswith(('.csv','.json')) or name=='inputs' else 'logs'
        (exp/dest/(name.replace('.log','.txt').replace('.out','.txt'))).write_bytes(tf.extractfile(m).read())

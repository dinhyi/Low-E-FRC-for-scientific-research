"""Fetch small diagnostic CSV files by exact name and check digest."""
from remote18 import *
import tarfile,hashlib
names=[case+'_'+k+'.csv' for case in ('Near',) for k in ('hist','lines','modes','refine')]+['common_refs.csv','polarization.csv','legs.csv','near_wall.csv','Near_disk.csv']
out=call('set -e; cd $e/compare; tar czf tables.tgz '+' '.join(names)+'; sha256sum tables.tgz; df -PB1 "$HOME"','tables-transfer.txt')
p=get(['compare/tables.tgz'])/'tables.tgz'
assert hashlib.sha256(p.read_bytes()).hexdigest() in out
with tarfile.open(p) as arc:
    assert sorted(arc.getnames())==sorted(names)
    for i in names:
        (exp/'results'/i).write_bytes(arc.extractfile(i).read())

import zipfile,hashlib,json,time,sys
from pathlib import Path
def verify(exp,j):
    archive=exp/"private/archive"/j/"fields.zip"
    expect=json.loads((exp/'logs'/(j+'.json')).read_text())
    checked={}
    split=(j=='1438778')
    # Release only entire verified snapshots. Keep steps 40 and 80 on the cluster.
    frames=sorted({k.split('/')[0] for k in expect}-{'step000040','step000080'}) if split else []
    paths=[exp/'private/frames'/j/(f+'.zip') for f in frames] if split else [archive]
    if split:expect={k:v for k,v in expect.items() if k.split('/')[0] in frames}
    assert len(paths)==(13 if split else 1)
    for part in paths:
      with zipfile.ZipFile(part) as z:
        for p in z.infolist():
            if p.is_dir():continue
            k=p.filename if split else p.filename[7:]
            assert p.filename.startswith(part.stem+'/')
            assert k not in checked and k in expect
            h=hashlib.sha256()
            n=0
            with z.open(p) as f:
                for b in iter(lambda:f.read(2**22),b''):
                    h.update(b)
                    n+=len(b)
            checked[k]=[n,h.hexdigest()]
            assert expect[k]==checked[k],k
    assert checked==expect and len(checked)=={'1438683':84,'1438778':156}[j]
    proof=dict(approved_snapshots=frames,job=j,files=len(checked),bytes=sum(v[0] for v in checked.values()),archive_bytes=sum(p.stat().st_size for p in paths),
             manifest_sha256=hashlib.sha256(json.dumps(checked,sort_keys=True).encode()).hexdigest(),
             archive=[p.relative_to(exp).as_posix() for p in paths],verified=True)
    print(proof,flush=True)
    (exp/'logs'/(j+'_verified.json')).write_text(json.dumps(proof,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    for job in sys.argv[1:]:verify(Path(__file__).resolve().parents[1],job)

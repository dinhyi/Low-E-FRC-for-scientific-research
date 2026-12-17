"""Read all compressed files and compare with the complete pre-release inventory."""
from pathlib import Path
import zipfile,json,hashlib
E=Path(__file__).resolve().parents[1]
base={'1438721':'runs/job-1438721/fields','1448410':'experiments/02_v5_peripheral_hyper_resistivity_4us/runs/job-1448410/fields'}
steps={'1438721':list(range(0,121,20)),'1448410':[0,3200,4800,6400,8000]}

selected={'1438721':[0,20,40,60,80,120],'1448410':[0,3200,4800,6400]}
def verify():
 inventory=json.loads((E/'logs/archives.json').read_text())
 assert inventory.keys()==base.keys()
 proof={}
 for j,frames in selected.items():
    m={}
    archives=[]
    for i in frames:
        f='step%06d'%i
        options=sorted((E/'private').glob('*/'+j+'/'+f+'.zip'))
        p=E/'private'/j/(f+'.zip')
        if not p.exists():p=options[0]
        archives.append(p.relative_to(E).as_posix())
        with zipfile.ZipFile(p) as z:
            for o in z.infolist():
                if o.is_dir():continue
                k=o.filename
                assert k.startswith(f+'/') and k not in m and k in inventory[j]
                h=hashlib.sha256()
                with z.open(o) as stream:
                    for b in iter(lambda:stream.read(4194304),b''):h.update(b)
                m[k]=[o.file_size,h.hexdigest()]
                assert m[k]==inventory[j][k],k
    assert m=={k:v for k,v in inventory[j].items() if int(k[4:10]) in frames} and len(m)==12*len(frames)
    proof[j]=dict(sha256=hashlib.sha256(json.dumps(m,sort_keys=True).encode()).hexdigest(),files=len(m),
                  bytes=sum(v[0] for v in m.values()),archives=archives)
 return proof
if __name__=="__main__":print(json.dumps(verify(),indent=2))

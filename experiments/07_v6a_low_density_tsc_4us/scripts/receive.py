"""Import the small receipt and compare evolution without modifying prior experiments."""
from pathlib import Path
import io, json, tarfile, sys
import pandas as pd
import numpy as np

E=Path(__file__).resolve().parents[1]
A=E.parent/'03_v5_tsc_4us/results/tsc'
D=E/'results'
H=E.parent/"04_v6a_body_diagonal_tsc_4us/results"
T=[0,1600,2400,3200,4000]
def receive(package):
    with tarfile.open(package) as tf:
        for item in tf:
            name=item.name
            assert (item.isfile() and Path(name).name==name and name.isascii() and ":" not in name and
                    Path(name).suffix in (".txt",".csv",".json",".npz") or item.isfile() and name=="inputs")
            assert 0<item.size<10**7
            content=tf.extractfile(item).read()
            if name in ('energy.txt','rho_bounds.txt','count.txt','extrema.txt'):
                key=name[:-4]
                stride=dict(energy=40,rho_bounds=20).get(key,1)
                a=np.loadtxt(io.BytesIO(content),ndmin=2)
                assert np.isfinite(a).all()
                np.testing.assert_array_equal(a[:,0],np.arange(0,8001,stride))
                np.testing.assert_allclose(a[:,1],a[:,0]*.5e-9,rtol=1e-11)
                if key=='count':assert np.all(a[:,2:4]==262144000)
                if key=='extrema':assert (a[:,5]>=0).all()
                for lo in range(0,len(a),4001):
                    nm=key+(f'_{lo}' if stride==1 else '')+'.csv'
                    header=(A/nm).read_text().splitlines()[0]
                    assert a.shape[1]==len(header.split(','))
                    output=io.StringIO()
                    np.savetxt(output,a[lo:lo+4001],fmt=['%d']+['%.14e']*(a.shape[1]-1),
                               header=header,comments='',delimiter=',')
                    (D/nm).write_text(output.getvalue(),encoding='ascii',newline='\n')
                continue
            if name.endswith('.txt'):
                content=('\n'.join(x.rstrip() for x in content.decode().splitlines()).strip()+'\n').encode()
            target=(E/'logs' if name.endswith('.txt') else D)/name
            assert not target.exists() or target.read_bytes()==content
            target.write_bytes(content)

if __name__=="__main__":
    receive(sys.argv[1])

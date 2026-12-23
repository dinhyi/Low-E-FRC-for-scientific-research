"""Run inside a completed case directory, before releasing this job's scratch."""
from pathlib import Path
import sys,numpy as np
from scipy.ndimage import map_coordinates,gaussian_filter
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'03_v5_tsc_4us/scripts'))
from tsc import read_plot
out=Path(sys.argv[1])
r=(np.arange(40)+.5)*.01
phi=np.arange(128)*np.pi/64
c,s=np.cos(phi),np.sin(phi)
def sample(d,axes,sigma):
    x,y,z=axes
    iz=np.where(abs(z)<.4)[0]
    idx=np.stack([(r[:,None]*p-a[0])/.01 for p,a in [(c,x),(s,y)]])
    def extract(k):
        a=d[k]
        if sigma:a=gaussian_filter(a,sigma/10.,mode='wrap')
        return np.stack([map_coordinates(a[:,:,i],idx,order=3) for i in iz])
    fields=[extract('rho')]
    for name in ['B','E']:
        if name+'x' not in d:continue
        a,b=extract(name+'x'),extract(name+'y')
        fields.extend([a*c+b*s,b*c-a*s,extract(name+'z')])
    f=np.fft.rfft(fields,axis=-1,norm='forward')[...,1:9]
    return f,z[iz]
data={'r':r}
for name,step,count in [('mid',100,49),('fields',800,7)]:
    paths=sorted(Path(name).glob('step*/Header'))
    assert len(paths)==count
    for j,path in enumerate(paths):
        k,t,axes,d=read_plot(path.parent,['rho','Bx','By','Bz']+(['Ex','Ey','Ez'] if name=='fields' else []))
        assert k==j*step and abs(t-k*5e-10)<1e-15
        for sigma in ([0,25,50] if name=='fields' else [0]):
            f,z=sample(d,axes,sigma)
            data[name+'_z']=z
            data.setdefault(name+str(sigma),[]).append(f.astype('complex64'))
    print(name,'completed',flush=True)
np.savez_compressed(out/'modes.npz',**data)
with np.load(out/'modes.npz') as saved:
    for key,v in data.items():
        assert np.isfinite(saved[key]).all() and np.array_equal(saved[key],v)
    assert saved['fields50'].shape==(7,7,80,40,8) and saved['mid0'].shape==(49,4,2,40,8)

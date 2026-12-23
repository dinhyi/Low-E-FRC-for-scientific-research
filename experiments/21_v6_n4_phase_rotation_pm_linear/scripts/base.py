from pathlib import Path
import sys
import numpy as np
exec(Path(__file__).with_name('reduce.py').read_text().split("data={'r':r}")[0])
data={'r':r}
for step in (0,3200,4800):
    root=out.parent/'03_v5_tsc_4us/runs/job-1449658/fields'
    k,t,axes,d=read_plot(root/f'step{step:06d}',['rho','Bx','By','Bz'])
    assert k==step
    for w in (0,25,50):
        f,z=sample(d,axes,w)
        data.setdefault('fields'+str(w),[]).append(f.astype('complex64'))
        data['fields_z']=z
    sl=(slice(30,130),slice(30,130),slice(79,81))
    f,z=sample({k:a[sl] for k,a in d.items()},[a[l] for a,l in zip(axes,sl)],0)
    data.setdefault('mid0',[]).append(f.astype('complex64'))
    data['mid_z']=z
np.savez_compressed(out/'C0.npz',**data)

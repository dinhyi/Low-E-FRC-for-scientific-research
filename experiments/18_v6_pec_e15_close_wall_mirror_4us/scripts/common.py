"""Recompute reference harmonics with the 18 regular-cell mask. No changes to earlier runs."""
from pathlib import Path
import runpy
globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name('compare.py'))).items() if not k.startswith('_')})
cases={'Hill':'03_v5_tsc_4us/runs/job-1449658','Sphere':'17_v6_pec_e10_4us/job-1468693','PEC':'15_v6_pec_e15_4us/job-1465863'}
axis=(np.arange(128)-63.5)*.01
sp=old.Cubic(axis,rotation=np.eye(3))
valid=np.loadtxt(base/('job-'+sys.argv[1])/'active.csv',delimiter=',').astype(bool)[:,:,None]
rows=[]
for c,path in cases.items():
    start={}
    for k in (0,3200,4800,6400,8000):
        _,_,ax,f=read_plot(base.parent/path/'fields'/('step%06d'%k),['Bx','By','Bz','rho'])
        crop=tuple(slice((len(v)-128)//2,(len(v)+128)//2) for v in ax)
        data=np.stack([f[l][crop] for l in ['Bx','By','Bz','rho']])
        data[3]/=q
        for mm in (0,25,50):
            if mm:
                den=gaussian_filter(valid.astype(float),(mm/10,mm/10,0),mode='constant')
                h=gaussian_filter(data*valid,(0,mm/10,mm/10,mm/10),mode='nearest')/np.maximum(den,1e-12)
            else:h=data*valid
            for label,val in [('B',sp.magnetic(h[:3])),('N',sp.scalar(h[3])[None])]:
                if not k:start[label,mm]=val,sp.samples.integral(val)
                init,norm=start[label,mm]
                _,delta,_=sp.transform(val-init,norm)
                rows.append(dict(case=c,ns=k/2,sigma=mm,field=label,**{'n'+str(j):delta[j] for j in range(1,7)},high=np.linalg.norm(delta[3:])))
        print(c,k,flush=True)
write('common_refs',rows)

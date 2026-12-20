"""Sensitivity to the path-length cap. Keep the same radial stop as the principal analysis."""
from analyze import *
job=sys.argv[1]
old.seeds=lambda:{f:.4*np.sqrt((1-np.sqrt(1-f))/2) for f in (.2,.4,.6,.8)}
rows=[]
for k in (14000,16000):
    _,_,ax,f=read_plot(base/('job-'+job)/'fields'/('step%06d'%k),['Bx','By','Bz'])
    for ds in (2,1):
        l=trace(ax,[f['Bx'],f['By'],f['Bz']],.4,ds*.001,np.eye(3),limit=12.,pec=True)
        for limit in (4,8,12):
            v=np.array([(x['distance_mm'] if x['distance_mm'] is not None and x['length_m']<=limit else np.inf) for x in l]).reshape(-1,2)
            mx=v.max(axis=1)
            rows.append(dict(ns=k//2,ds_mm=ds,limit_m=limit,both=int(np.isfinite(mx).sum()),within10=int((mx<=10).sum()),within15=int((mx<=15).sum()),within20=int((mx<=20).sum()),radius_dirs=sum(x['status']=='radius_limit' and x['length_m']<=limit+1e-8 for x in l),unresolved_dirs=int(np.isinf(v).sum())))
write('extended',rows)

from balance_scan import curl,average
from equilibrium import Q,MU
from lattice import cell_fields
import numpy as np
def stats(m,fields,n):
    b,e,ext=fields
    dx=.01
    J=[v/MU-y for v,y in zip(curl(b,dx,-1),ext)]
    def center(v):
        return np.stack([average(average(a,(i+1)%3,1),(i+2)%3,1) for i,a in enumerate(v)])
    grad=[(np.roll(n,-1,i)-n)/dx for i in range(3)]
    residual=[Q*(average(n,i,1)*e[i]-m.ti*grad[i]) for i in range(3)]
    norm=lambda v: np.linalg.norm(center(v),axis=0)
    err=norm(residual)
    drive=Q*(m.ti+m.te)*norm(grad)
    j=norm(J)
    em=norm(e)
    a=(np.arange(160)+.5)*dx-.8
    x,y,z=np.ix_(a,a,a)
    r=np.hypot(x,y)
    u=m.normalized_flux(r,z)
    core=(np.hypot(r,z)<.405)
    jpk=j[core].max()
    peak=np.unravel_index(np.argmax(j*core),j.shape)
    out=dict(Jpeak_MAm2=jpk/1e6,Jpeak_rz_m=[float(np.hypot(a[peak[0]],a[peak[1]])),float(abs(a[peak[2]]))])
    lo,hi=m.ramp()
    out.update(edge_r90_m=lo,edge_r10_m=hi,ramp_mm=(hi-lo)*1000)
    for key,mask in [('ramp',(r>=lo)&(r<=hi)&(abs(z)<.01)),('edge',(u>0)&(u<=.25)&(r>=m.ro)),('current',core&(j>.90*jpk)),('null_ring',np.hypot(r-m.ro,z)<.015),('core',core)]:
        out[key]=dict(cells=int(mask.sum()),residual_pct=100*np.linalg.norm(err[mask])/np.linalg.norm(drive[mask]),max_error_Nm3=err[mask].max(),Emax_Vm=em[mask].max())
    return out

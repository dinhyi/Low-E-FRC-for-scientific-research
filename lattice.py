"""Load periodic, native staggered 3-D fields through the Python WarpX interface."""
import numpy as np
from hill import MU,Q
from balance_scan import magnetic_force, _deposit, average, curl


def lattice(m,c,density):
    n = c.cells
    dx = 2*m.half_box/n
    halo=3
    a=np.arange(-n//2-halo,n//2+halo)*dx
    nodes=np.ix_(a,a,a)
    B,force=magnetic_force(m,nodes,dx)
    center=[v+dx/2 for v in nodes]
    R=np.sqrt(sum(v*v for v in center))
    V=m.bc*center[2]*(2+(m.radius/np.maximum(m.radius,R))**3)/3
    cut=(m.radius+m.screen_start)*.5
    H=[]
    for i in range(3):
        grad=(V-np.roll(V,1,i))/dx
        Rsq=nodes[i]**2+center[(i+1)%3]**2+center[(i+2)%3]**2
        H.append(np.where(Rsq>cut**2,(B[i]-grad)/MU,0.))
    crop=(slice(halo,-halo),)*3
    jext=[v[crop].copy() for v in curl(H,dx,-1)]
    b=[v[crop].copy() for v in B]
    if c.balance=="hill" and not c.mode:
        raw=m.density(np.hypot(nodes[0],nodes[1]),nodes[2])[crop]
        e=[m.ti*np.log(np.roll(raw,-1,i)/raw)/dx for i in range(3)]
    else:
        nd=_deposit(density,2)
        e=[(force[i][crop]/Q-m.te*(np.roll(nd,-1,i)-nd)/dx)/average(nd,i,1)
           for i in range(3)]
    return b,e,jext


def install(warpx,libwarpx,fields):
    amr=libwarpx.amr
    for name,components in zip(("Bfield_fp","Efield_fp","hybrid_current_fp_external"),fields):
        for i,v in enumerate(components):
            mf=warpx.fields.get(name,dir=libwarpx.libwarpx_so.Direction(i),level=0)
            if libwarpx.libwarpx_so.Config.have_gpu:
                host=type(mf)(mf.box_array(),mf.dm(),mf.n_comp,mf.n_grow_vect,
                              amr.MFInfo().set_arena(amr.The_Pinned_Arena()),mf.factory)
            else:
                host=mf
            views=host.to_numpy(copy=False)
            if len(views)!=1:
                raise RuntimeError("This initializer requires a single grid block")
            a=views[0][...,0]
            g=(np.array(a.shape)-v.shape)//2
            indices=[(np.arange(s)-low)%len(v) for s,low in zip(a.shape,g)]
            a[:]=v[np.ix_(*indices)]
            if host is not mf:
                amr.htod_memcpy(mf,host)
            del views,a,host


def cell_fields(fields):
    b,e,_=fields
    out={}
    for i,k in enumerate("xyz"):
        out["B"+k]=average(b[i],i,1)
        out["E"+k]=average(average(e[i],(i+1)%3,1),(i+2)%3,1)
    return out


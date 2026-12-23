"""Read existing plotfiles on SCNet. SI coordinates, fields in T, MV/m and 1e21 m^-3."""
import sys
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.integrate import cumulative_trapezoid
from analyze import read_plot,base,q,flux
from shape20 import fieldstats
from pathlib import Path

def paths(axis,B):
    # Same inner crossings and trilinear unit tangent as analyze.trace. Forward only.
    u,phi=np.meshgrid([.2,.4,.6,.8],np.arange(16)*np.pi/8,indexing='ij')
    r=.4*np.sqrt((1-np.sqrt(1-u))/2)
    p=np.stack([r*np.cos(phi),r*np.sin(phi),0*r],axis=-1).reshape(-1,3)
    origin=np.array([a[0] for a in axis])[:,None]
    def vel(x):
        v=np.array([map_coordinates(b,(x.T-origin)/.01,order=1,mode='nearest') for b in B]).T
        m=np.linalg.norm(v,axis=1)
        assert m.min()>1e-9
        return v/m[:,None]
    ds=.002
    hist=[p.copy()]
    ended=np.zeros(64,bool)
    half=ended.copy()
    back=ended.copy()
    for j in range(1,2001):
        ids=np.where(~ended)[0]
        if not len(ids):break
        x=p[ids]
        a=vel(x);b=vel(x+.001*a);c=vel(x+.001*b);d=vel(x+.002*c)
        y=x+ds*(a+2*b+2*c+d)/6
        p[ids]=y
        ended[ids[np.linalg.norm(y/[1,1,1.5],axis=1)>=.52]]=True
        z,w=x[:,2],y[:,2]
        i=np.where((((z<0)&(w>=0))|((z>0)&(w<=0)))&~ended[ids])[0]
        if i.size:
            m=x[i]+(z[i]/(z[i]-w[i]))[:,None]*(y[i]-x[i])
            outer=np.linalg.norm(m[:,:2],axis=1)>.4/np.sqrt(2)
            half[ids[i[outer&(z[i]<0)]]]=True
            ok=(~outer)&(z[i]>0)&half[ids[i]]
            k=ids[i[ok]]
            p[k]=m[ok]
            ended[k]=back[k]=True
        if j%4==0 or ended.all():hist.append(p.copy())
    return np.stack(hist,axis=1).astype('f'),back

def sample(k):
    path=(base.parent/'19_v6_periodic_e15_tsc_4us/job-1479080/8000' if k<=8000 else base/'job-1479898')
    s,t,ax,f=read_plot(path/'fields'/('step%06d'%k),['Bx','By','Bz','rho','Ex','Ey','Ez'])
    assert s==k and abs(t-k*5e-10)<1e-15
    x,y,z=ax
    assert tuple(map(len,ax))==(160,160,240) and np.allclose([x[79],y[80],z[124]],[-.005,.005,.045])
    g=fieldstats(ax,f,k)
    n=f['rho']/(q*1e21)
    e=np.sqrt(sum(f['E'+c]**2 for c in 'xyz'))/1e6
    bz=f['Bz']
    r=np.arange(111)*.005
    th=np.arange(128)*np.pi/64
    ij=np.array([r[:,None]*np.cos(th),r[:,None]*np.sin(th)])*100+79.5
    mean=np.stack([map_coordinates(arr,ij,order=1).mean(1) for arr in bz.transpose(2,0,1)],axis=1)
    psi=2000*np.pi*cumulative_trapezoid(r[:,None]*mean,r,initial=0,axis=0)
    h=dict(x=x,z=z,r=r,psi=psi,nxy=n[:,:,119:121].mean(2),nxz=n[:,79:81,:].mean(1),
           bxy=bz[:,:,119:121].mean(2),bxz=bz[:,79:81,:].mean(1),
           exy=e[:,:,124],exz=e[:,80,:])
    if k in [0,8000,12000,16000]:
        h['lines'],h['back']=paths(ax,[f['B'+c] for c in 'xyz'])
    out=base/'evolution'
    out.mkdir(exist_ok=True)
    np.savez_compressed(out/('slice%d.npz'%k),**{a:b.astype('f') for a,b in h.items()},
                        step=s,job=1479080 if k<=8000 else 1479898,flux=flux(bz,ax),**g)
    print(s,t,g['Emax_Vm'],flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:sample(int(k))


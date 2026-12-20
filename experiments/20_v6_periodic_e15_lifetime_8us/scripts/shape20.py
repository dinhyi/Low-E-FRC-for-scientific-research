"""Axisymmetric shape proxy, full-volume excursions & equality at overlap."""
import numpy as np
from scipy.ndimage import map_coordinates,gaussian_filter1d
from scipy.integrate import cumulative_trapezoid
from scipy.constants import elementary_charge
def crossing(x,y):
    hits=np.where((y[:-1]<0)&(y[1:]>=0))[0]
    if not len(hits):return np.nan
    i=hits[0]
    return x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])
def geom(ax,B):
    x,y,z=ax
    r=np.arange(0,.521,.001);a=np.arange(256)*np.pi/128
    b=map_coordinates(B,[r[:,None]*np.cos(a)*100+79.5,r[:,None]*np.sin(a)*100+79.5,np.full((len(r),256),119.5)],order=1)
    psi=cumulative_trapezoid(b.mean(1)*r,r,initial=0)
    i=psi.argmin()
    rs=crossing(r[i:],psi[i:])
    g=dict(rs_m=rs,ro_m=r[i])
    for width in [10,25,50]:
        r2=(x[:,None]**2+y**2)
        w=np.exp(-.5*r2/(.001*width)**2)
        bz=gaussian_filter1d((w.ravel()@B.reshape(-1,len(z)))/w.sum(),width/10)
        plus=crossing(z[120:],bz[120:])
        minus=crossing(-z[119::-1],bz[119::-1])
        g.update({f'Xplus_{width}_m':plus,f'Xminus_{width}_m':-minus,f'E_{width}':(plus+minus)/(2*rs)})
    return g
def fieldstats(ax,f,k):
    x,y,z=np.ix_(*ax)
    w=np.sqrt(x*x+y*y+(z/1.5)**2)
    e=np.sqrt(sum(f['E'+c]**2 for c in 'xyz'))
    n=f['rho']/elementary_charge
    i=np.unravel_index(e.argmax(),e.shape)
    g=dict(ns=k/2,Emax_Vm=e[i],x_m=ax[0][i[0]],y_m=ax[1][i[1]],z_m=ax[2][i[2]],r_ell_m=w[i],
        nmin=n.min(),n_low=(n<1e20).sum(),E_high=(e>5e5).sum())
    for label,m in [('core',w<=.4),('edge',(w>.4)&(w<.52)),('shell',w>=.52)]:
        g[label+'_Emax']=e[m].max()
        g[label+'_low']=np.count_nonzero(m&(n<1e20))
        g[label+'_high']=np.count_nonzero(m&(e>5e5))
    return dict(**g,**geom(ax,f['Bz']))

"""Check whether the late decline is due to displacement along z or radial integration."""
from pathlib import Path
import sys,numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.ndimage import map_coordinates
E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/'05_v6b_smooth_tsc_4us/scripts'))
from analysis import TRIAL,raw_frame
folder=E/'runs'/('job-'+(E/'long.id').read_text().split(';')[0].strip())
print('time_ns,peak_mWb,z_m,cubic_mid_mWb,negative_Bz_integral_mWb')
for ns in (0,1600,2400,3200,4000):
    a,f=raw_frame(TRIAL,ns,folder,['Bz'])
    r=np.linspace(0,.5,501)
    theta=np.arange(256)*np.pi/128
    xy=(np.stack([r[:,None]*np.cos(theta),r[:,None]*np.sin(theta)])-a[0])/.01
    def curve(b,order):
        y=map_coordinates(b,xy,order=order).mean(axis=1)
        return -2e3*np.pi*cumulative_trapezoid(r*y,r,initial=0).min()
    b=f['Bz']
    zz=np.where(abs(a)<.42)[0]
    best,k=max((curve(b[:,:,k],1),k) for k in zz)
    mid=(b[:,:,79]+b[:,:,80])/2
    mask=a[:,None]**2+a[None,:]**2<.5**2
    print(ns,best,a[k],curve(mid,3),-np.minimum(mid[mask],0).sum()*.1,sep=',')

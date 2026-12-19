"""Independent check of resolution and azimuthal variation of the disk flux."""
from pathlib import Path
import numpy as np,sys,csv
from scipy.ndimage import map_coordinates
from scipy.integrate import cumulative_trapezoid
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(Path.cwd()/'v1'))
from plotfile import read_plot
def extract(folder,step):
    k,t,ax,a=read_plot(folder/('step%06d'%step),['Bz'])
    assert k==step
    phi=np.arange(256)*np.pi/128
    r=np.linspace(0,.46,461)
    x,y=[r[:,None]*v for v in (np.cos(phi),np.sin(phi))]
    idx=[(u-v[0])/.01 for u,v in zip([x,y,x*0],ax)]
    z=map_coordinates(a['Bz'],idx,order=3)
    loc=-2000*np.pi*cumulative_trapezoid(z*r[:,None],r,axis=0,initial=0)
    flux=loc.mean(axis=1)
    j=flux.argmax()
    return dict(ns=k/2,cubic_flux_mWb=flux[j],O_radius_m=r[j],azimuthal_spread_pct=100*loc[j].std()/flux[j],
          Bz_center_T=z[0,0],Bz_std_O_T=z[j].std(),Bz_r04_mean_T=z[400].mean(),Bz_r04_std_T=z[400].std())
if __name__=='__main__':
    for tag,folder in [('Hill',base.parent/'03_v5_tsc_4us/runs/job-1449658/fields'),('PEC',base/('job-'+sys.argv[1])/'fields')]:
        with (base/'compare'/(tag+'_disk.csv')).open('w',newline='') as f:
            for k in [0,3200,4800,6400,8000]:
                if k>int(sys.argv[2]):break
                a=extract(folder,k)
                if not k:w=csv.DictWriter(f,a.keys());w.writeheader()
                print(tag,a,flush=True);w.writerow(a)

"""Single CPU, existing plotfiles only. Run from the deployed V5 root."""
from pathlib import Path
import sys, os, hashlib, csv
import numpy as np
from scipy.ndimage import map_coordinates, gaussian_filter
E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/'05_v6b_smooth_tsc_4us/scripts'))
from analysis import TRIAL,NAMES,raw_frame,v4
r=np.arange(1,365)*.00125
z=(np.arange(-54,54)+.5)*.01
ang=np.arange(128)*np.pi/64
C,S=np.cos(ang),np.sin(ang)
idx=(r[:,None,None]*np.array([C,S])[None,:,:]).transpose(1,0,2)/.01+79.5
def coeff(x):
    # B, E in cylindrical components on a regular mesh; cubic in transverse plane.
    q=np.fft.rfft(x,axis=-1,norm='forward')
    return q[..., [2,4]].transpose(2,0,1)
def sample(x):
    return np.stack([map_coordinates(q,idx,order=3) for q in x.transpose(2,0,1)[26:134]])
def project(f,w):
    def get(k):
        a=f[k]
        return sample(gaussian_filter(a,w/10.,mode='nearest') if w else a)
    out=[]
    x,y=get('Bx'),get('By')
    out.extend([coeff(x*C+y*S),coeff(y*C-x*S),coeff(get('Bz')),coeff(get('rho')/v4.Q)])
    # discard nonessential E components after cylindrical projection
    out.append(coeff(get('Ey')*C-get('Ex')*S))
    return np.stack(out,axis=1)
def main(tag,job):
    path=next(E.parent.glob('*/runs/job-'+job))
    assert (path/'inputs').read_text()==(E.parent/'03_v5_tsc_4us/runs/job-1449658/inputs').read_text()
    meta={'r':r,'z':z,'names':np.array(['Br','Bphi','Bz','ni','Ephi']),'job':job}
    widths=[0,25,50]
    base={}
    for ns in [0,2400,3200,4000]:
        axis,f=raw_frame(TRIAL,ns,path,NAMES[:6])
        np.testing.assert_allclose(axis[26:134],z,atol=1.e-14)
        for w in [0]:
            a=project(f,w)
            if not ns:base[w]=a
            else:
                for i,n in enumerate([2,4]):
                    if n==2:continue
                    delta=a[i]-base[w][i]
                    assert np.isfinite(delta).all()
                    meta[f'n{n}_t{ns}_w{w}']=delta.astype('complex64')
        print(tag,ns,flush=True)
        del f
    dest=E/'results'/(tag+'_fine.npz')
    with dest.open('xb') as stream:np.savez_compressed(stream,**meta)
    print(dest.name,dest.stat().st_size,hashlib.sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main('R25',(E/'long.id').read_text().split(';')[0].strip())

    from diagnose12 import evaluate, checks,peaks,surfs
    import pandas as pd
    with np.load(E/'results/R25_fine.npz') as pack:
        for t in [2400,3200,4000]:evaluate('R25',pack,4,t,0)
    for nm,q in [('fine_crosscheck',checks),('fine_peaks',peaks),('fine_surfaces',surfs)]:
        pd.DataFrame(q).to_csv(E/'results'/(nm+'.csv'),index=False)
    print(checks,flush=True)
    print('DONE')

"""Read both raw runs on site. Keep only n=4 complex coefficients and small tables."""
from pathlib import Path
from dataclasses import replace
import sys
import numpy as np

E=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(E.parent/'04_v6a_body_diagonal_tsc_4us/scripts'))
from analysis import Cubic, smooth, basis, returns, v4, raw_frame, TRIAL, region, NAMES, write
times=[0,1600,2400,3200,4000]

def project(n,src,out):
    trial=replace(TRIAL,cells=n,name=f'hill{n}')
    part=region(n)
    modes,history,lines,coeff=[],[],[],{}
    R=basis('z')
    for ns in times:
        axis,f=raw_frame(trial,ns,src,NAMES)
        a=axis[part]
        values=np.stack([f[k][(part,)*3] for k in NAMES[:4]])
        if ns==0:
            sp=Cubic(a,rotation=R)
            baseline={}
            coeff['weights']=sp.weights
        filt=smooth(values,sp.d,50)
        for k,u in [('B',sp.magnetic(filt[:3])),('N',sp.scalar(filt[3])[None,...])]:
            if ns==0:baseline[k]=u,sp.samples.integral(u)
            ref,norm=baseline[k]
            c,amp,total=sp.transform(u-ref,norm)
            c0,ab,_=sp.transform(u,norm)
            row=dict(grid=n,time_ns=ns,field=k,total_pct=total,absolute4_pct=ab[4],
                     **{f'n{m}':amp[m] for m in range(13)})
            modes.append(row)
            coeff[k+str(ns)]=(c if ns else c0)*100*np.sqrt(2/norm)
        geo=v4.geometry(f['Bz'],axis,.4)
        flux=geo['midplane_reversed_flux_mWb']
        if ns==0:phi0=flux
        rec,details=returns(ns,axis,f,R)
        lines.extend(dict(grid=n,**d) for d in details)
        history.append(dict(grid=n,flux_mWb=flux,loss_pct=100*(1-flux/phi0),
                            elongation=geo['apparent_elongation'],**rec))
        print(n,ns,'B4 N4',modes[-2]['n4'],modes[-1]['n4'],'return',rec['both_10mm'],flush=True)
        del f,values,filt
    np.savez_compressed(out/f'c{n}.npz',**coeff)
    for label,rows in [('modes',modes),('lines',lines),('history',history)]:
        write(out,str(n)+'_'+label+'.csv',rows)

if __name__=='__main__':
    n=int(sys.argv[1])
    assert n in (112,160)
    out=E/'analysis'
    out.mkdir(exist_ok=True)
    project(n,Path(sys.argv[2]),out)

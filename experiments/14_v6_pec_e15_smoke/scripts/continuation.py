"""Verify the effect of exterior continuation on the 50 mm smoothing kernel."""
from pathlib import Path
import sys,json
import numpy as np
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here),str(here.parents[1]/'05_v6b_smooth_tsc_4us/scripts')]
from analysis import Cubic,smooth
import load14 as a
from pilot import init14b as b
b.here=here
def run():
    sp=Cubic(a.x+.005,rotation=np.eye(3))
    B=a.make()[0]; C=b.make()[0]
    r=np.hypot(a.x[:,None],a.y[None,:])
    diff=max(abs(t-u)[r<a.rw+.025].max() for t,u in zip(B,C))
    assert diff==0.
    def estimate(field):
        dat=np.stack([.5*(v+np.roll(v,-1,i)) for i,v in enumerate(field)])[:,:,:,16:144]
        g=sp.magnetic(smooth(dat,.01,50))
        return sp.transform(g,sp.samples.integral(g))[1][4]
    from pandas import read_csv
    out={'max_delta_T_inside_plus_25mm':float(diff)}
    for label,field in [('pilot',C),('final',B)]:
        path=here.parent/('logs/pilot' if label=='pilot' else 'results')
        target=read_csv(path/'modes.csv').query('step==0 and field=="B" and sigma_mm==50').n4_abs_pct.iloc[0]
        val=estimate(field)
        print(label,val,target)
        assert abs(val-target)<1.e-8
        out[label+'_smooth4_pct']=float(val)
    (here.parent/'results/continuation.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()

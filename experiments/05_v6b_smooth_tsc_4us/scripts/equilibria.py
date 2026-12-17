"""Measure the change in discrete force balance without editing V3–V5."""
from analysis import *
from rotated import arrays
from equilibrium import Hill
from scipy.optimize import brentq
if __name__=='__main__':
    records={}
    for tag,model in [('z',Hill()),('smooth',Smooth())]:
        density,fields,check=arrays(model,160,'z')
        if tag=='smooth':
            check['seed_radii_m']=list(seeds().values())
            assert abs(model.normalized_flux(.4,0.))<1e-6
        else:
            check['seed_radii_m']=[.4*np.sqrt((1-np.sqrt(1-f))/2) for f in (.2,.4,.6,.8)]
        check['analytic']=model.report()
        print(tag,check['pressure_error_pct'],check['seed_radii_m'])
        records[tag]=check
        del density,fields
    (EXP/'results/equilibria.json').write_bytes(json.dumps(records,indent=2).encode()+b'\n')

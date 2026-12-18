"""Read-only acceptance tests. Hill tube volume derivative from elliptic integrals."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ellipk, ellipe
home=Path(__file__).resolve().parents[1]
def read(*names):
    return pd.concat([pd.read_csv(home/'results'/(n+'.csv')) for n in names],ignore_index=True)
tab=read('screening').set_index('case_id',verify_integrity=True)
assert (tab.gs_residual < 2.1e-10).all()
assert (tab.passes_flux_80mWb == (tab.phi_p_mWb>=80)).all()
assert (tab.passes_interchange == (tab.D_min>0)).all()
assert np.isclose(tab.loc['Hill000_10','phi_p_mWb'],90.77944,atol=.0001)
assert np.isclose(tab.loc['Smooth001_10','phi_p_mWb'],94.146878,atol=.0001)
p=read('profiles','fine_profiles')
h=p[p.case_id=='Hill000_10']
u=h.u.to_numpy()
x=np.sqrt(1-u)
m=2*x/(1+x)
K=ellipk(m)
T=np.pi*.4**3/2*K/np.sqrt((1+x)/2)
G=(ellipe(m)/((1-m)*K)-1)/(2*m*x*(1+x)**2)-1/(4*x*(1+x))
errT=np.max(abs(h['T']/T-1))
errG=np.max(abs(h.geometry/G-1))
print('Hill elliptic integral, maximum relative errors',errT,errG)
Dexact=G-.54/(.1+.9*u)
print('Most unstable u, D analytical',u[Dexact.argmin()],Dexact.min())
assert errT < 2e-5 and errG < 6e-4
assert abs(Dexact.min()-min(h.D)) < 1e-5 and u[Dexact.argmin()]==u[np.argmin(h.D)]
# Separate volume integration error from GS interpolation across the current jump.
from gs import GS, Law
g=GS(Law('Hill'))
g.xo=1/np.sqrt(2)
g.flux=lambda r,z: 4*r**2*(1-r**2-z**2)
ge,te=g.geometry(u,384,.0005)
print('Analytic flux to volume test',max(abs(te/T-1)),max(abs(ge/G-1)))
assert max(abs(te/T-1))<1e-5 and max(abs(ge/G-1))<1e-5
checks=read('refinement','fine_checks')
mid=read('midplane','fine_midplane')
for idx,z in tab[tab.selection=='recommended'].iterrows():
    r=checks[checks.case_id==idx]
    f=p[p.case_id==idx]
    j=mid[mid.case_id==idx]
    assert len(r)==4 and len(f)==961 and len(j)==1201
    assert np.max(abs(r.D_min-z.D_min))<.0003 and np.max(abs(r.phi_p_mWb-z.phi_p_mWb))<.01
    assert np.isclose((f.geometry-f.dpdu*.6/f.p).min(),z.D_min,atol=1e-8)
    assert min(z.D_min,z.extended_D_min)>.1 and z.p_s>z.ps_critical
    assert z.pde_relative<5e-5 and z.sep_current_jump==0 and z.extra_rays==0
    assert abs(z.sep_m-.4)+abs(z.X_m-.4)<1e-8
    print(idx,'J peak MA/m2',abs(j.Jphi_Am2).max()/1e6,'D min',r.D_min.values,z.D_min)
for name in ('pressure','stability','midplane','pareto'):
    assert (home/'fig'/(name+'.png')).stat().st_size>10000
print('Checks passed',len(tab))

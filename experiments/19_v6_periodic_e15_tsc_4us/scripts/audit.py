"""Independent design checks and proposed diff against the experimental 02 copy."""
from verify import *
import difflib
root=out.parents[2]
p2=next((root/'experiments').glob('02_*'))/'scripts/peripheral.patch'
s=p2.read_text(encoding='utf-8')
assert s.count('+                    const Real w_shell = peripheral_weight(')==3
start=s.index('+    // begin peripheral weight')
stop=s.index('+    // end peripheral weight')
f=''.join(t[1:] for t in s[start:stop].splitlines(keepends=True))
# Generate an incremental patch using the true original line numbers in the patched source.
p='HybridPICSolveE.cpp'
old=s.splitlines()
i=next(i for i,t in enumerate(old) if t.startswith('@@ -32,'))
j=next(j for j,t in enumerate(old) if t.startswith('@@ -1056,'))
base=[l[1:]+'\n' for l in old[i+1:j] if not l.startswith('-')]
assert len(base)==25
b=''.join(base)
new=b.replace('const Real r2 = x*x + y*y + z*z;', 'const Real ze = z / Real(1.5);\n        const Real r2 = x*x + y*y + ze*ze;')
patch=''.join(difflib.unified_diff(base,new.splitlines(keepends=True),'a/'+p,'b/'+p))
import re
patch=re.sub(r'@@ -(\d+),7 \+(\d+),8 @@',lambda h:'@@ -%d,7 +%d,8 @@'%(int(h[1])+31,int(h[2])+31),patch)
assert '+        const Real ze' in patch
(out.parent/'scripts'/'ellipsoid.patch').write_bytes(patch.encode())
rows=[]
for tag,M,L,B in cases[:4]:
    nz=round(200*L);cells=160*160*nz
    rows.append(dict(case=tag,nz=nz,cells=cells,protons=64*cells,z_screen_out=min(.76*M.E,L-.04),
        z_buffer_cells=round((L-min(.76*M.E,L-.04))*100),init_bytes=cells*904,
        five_frames_GB=1.474623524*nz/160,minutes_8sub_linear=4121/60*nz/160))
save('budget',rows)
masks=[]
for i in range(3):
    x,y,z=np.ix_(*[(np.arange(-n,n)+.5*(j==i))*.01 for j,n in enumerate([80,80,120])])
    r2=x*x+y*y+(z/1.5)**2
    t=np.clip((np.sqrt(r2)-.5)/.06,0,1)
    w=t**3*(10-15*t+6*t*t)
    q2=(np.rint(200*x)**2+np.rint(200*y)**2)*9+4*np.rint(200*z)**2
    assert np.max(abs(w[q2<=90000]))<1e-14 and np.max(abs(w[q2>=112**2*9]-1))<1e-14
    masks.append(dict(component='xyz'[i],zero=int((q2<=90000).sum()),full=int((q2>=112**2*9).sum()),total=w.size))
save('weights',masks)
X,Z=np.ix_(np.linspace(0,.8,401),np.linspace(0,.8,401))
R=np.hypot(X,Z);w=np.clip((R-.52)/.24,0,1)
F=ref.bc*np.where(R<a,.5*((R/a)**2-1),(1-(1-w**3*(10-15*w+6*w*w))*(a/np.maximum(a,R))**3)/3)
diff=abs(F-ref.F(X,Z,.8,B03)).max()
assert diff<1e-10
u,G,P,D=criterion(1.5,960)
uc,Gc,Pc,Dc=criterion(1.5,320)
target=m.free(X,Z)
inside=m.rho(X,Z)<=1.
assert abs((target-m.bc/2*(m.rho(X,Z)**2-1))[inside]).max()<1e-11
from scipy.special import ellipk
from scipy.optimize import minimize_scalar
# -V' is proportional to the complete elliptic integral K(2d/(1+d))/sqrt(1+d).
def d_exact(u):
    d=np.sqrt(1-u)
    v=lambda y:np.log(ellipk(2*y/(1+y))/np.sqrt(1+y))
    return (v(d+1e-6)-v(d-1e-6))/(4e-6*d)-.6/(u+1/9)
o=minimize_scalar(d_exact,bounds=(.02,.98),method='bounded')
checks=dict(sphere03_max_F_T=diff,D_numerical_min=Dc.min(),D_grid_difference=abs(D-Dc).max(),
            D_elliptic_min=o.fun,u_elliptic=o.x,D_elliptic_difference=abs(d_exact(u)-Dc).max())
assert checks['D_elliptic_difference']<.001
print(checks)
(out/'audit.json').write_text(json.dumps(checks,indent=2)+'\n')


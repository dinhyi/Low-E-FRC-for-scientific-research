"""Generate design-only C++ diff and verify the flat file mapping (no compilation)."""
from pathlib import Path
import numpy as np, difflib
import re
here=Path(__file__).resolve().parent
root=here.parents[2]
v5=(root/'v5/LowEFRC.H').read_text(encoding='utf-8')
s=v5
def sub(old,new,times=1):
    global s
    assert s.count(old)==times,old
    s=s.replace(old,new)
sub('one cube','one rectangular block')
sub('int const s = n / 2;', 'int const s = n / 2, sz = 120;')
sub('int const volume = s*s*s;', 'int const volume = s*s*sz;')
sub('z = (k+n)%n;', 'z = (k+2*sz)%(2*sz);')
sub(' + z/s;', ' + z/sz;')
sub(' + y%s)*s + z%s;', ' + y%s)*sz + z%sz;')
sub('int const s = n/2;', 'int const s = n/2, sz = 120;')
sub('64L*s*s*s','64L*s*s*sz')
sub('z0 = s*','z0 = sz*')
sub('plane(s*s*8*13)','plane(s*sz*8*13)')
sub('k < s;', 'k < sz;')
sub('double const z = -0.8','double const z = -1.2')
sub('LOW_E_FRC_INIT','LOW_E_FRC19_INIT',2)
sub('int n = 0;', 'int n = 0, ny = 0, nz = 0; std::string tag;')
sub('ready >> n) && (n == 112 || n == 160)','ready >> tag >> n >> ny >> nz) && tag == "FRC19" && n == 160 && ny == n && nz == 240')
sub('length(d) == n &&','length(d) == (d==2 ? nz : n) &&')
sub('geometry.ProbLo(d) == -0.8 && geometry.ProbHi(d) == 0.8','geometry.ProbLo(d) == (d==2 ? -1.2 : -0.8) && geometry.ProbHi(d) == (d==2 ? 1.2 : 0.8)')
sub('expected a periodic box from -0.8 to 0.8 m matching ready.txt','expected FRC19 periodic 160x160x240')
sub('113L*(n/2)*(n/2)*(n/2)','113L*(n/2)*(n/2)*(nz/2)')
sub('64L*n*n*n','64L*n*ny*nz')
sub('Low-E FRC initialized: cells=', 'FRC19 initialized: 160x160x240, transverse=')
diff=difflib.unified_diff(v5.splitlines(True),s.splitlines(True),'a/LowEFRC.H','b/LowEFRC.H')
(here/'loader.patch').write_bytes(''.join(diff).encode())
# Apply both successive diffs against local unmodified 26.11 in memory using exact context.
def apply(src,file):
    t=src.splitlines()
    p=file.read_text(encoding='utf8').splitlines()
    groups=[i for i,l in enumerate(p) if l.startswith('@@')]+[len(p)]
    for i,j in reversed(list(zip(groups,groups[1:]))):
        k=int(re.match(r'@@ -(\d+)',p[i])[1])-1
        old=[l[1:] for l in p[i+1:j] if l.startswith((' ','-'))]
        new=[l[1:] for l in p[i+1:j] if l.startswith((' ','+'))]
        assert t[k:k+len(old)]==old,(file,k)
        t[k:k+len(old)]=new
    return '\n'.join(t)
path=root/'v5/runs/source/warpx-26.11/Source/FieldSolver/FiniteDifferenceSolver/HybridPICSolveE.cpp'
cpp=apply(path.read_text(encoding='utf-8'),next((root/'experiments').glob('02_*'))/'scripts/peripheral.patch')
cpp=apply(cpp,here/'ellipsoid.patch')
assert cpp.count('const Real w_shell = peripheral_weight(')==3 and 'ze*ze' in cpp
assert apply(v5,here/'loader.patch')==s.rstrip('\n')
x,y,z=np.ix_(np.arange(160),np.arange(160),np.arange(240))
q=4*(x//80)+2*(y//80)+z//120
t=((x%80)*80+y%80)*120+z%120
assert np.bincount((q*768000+t).ravel()).tolist().count(1)==6144000
print('PASS: in-memory patches, 6144000 unique cell indices, 8 x 694272000 bytes')


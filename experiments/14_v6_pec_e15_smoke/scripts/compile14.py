from pathlib import Path
import sys,shlex,shutil,subprocess as sp,tempfile
root=Path.cwd()
old=root/'build'
src=root/'source/warpx-26.11/Source'
here=Path(__file__).resolve().parent
out=here.parent/'build'
lib=old/'CMakeFiles/lib_3d.dir'
flags=dict(line.split(' = ',1) for line in (lib/'flags.make').read_text().splitlines() if line.startswith('CXX_'))
args=sum((shlex.split(flags[k]) for k in ('CXX_DEFINES','CXX_INCLUDES','CXX_FLAGS')),[])
link=shlex.split((old/'CMakeFiles/app_3d.dir/link.txt').read_text())
archive,=[w for w in link if w.startswith('lib/libwarpx.') and w.endswith('.a')]
objs=[]
for name,key,step in [('Initialization/WarpXInitData.cpp','multi_diags->FilterComputePackFlush(istep[0] - 1);',0),('Evolve/WarpXEvolve.cpp','multi_diags->FilterComputePackFlush( step );',10)]:
    f=src/name
    code=f.read_text().replace('#include "LowEFRC.H"','#include "PEC14.H"')
    assert code.count(key)==1
    code=code.replace('#include "WarpX.H"','#include "WarpX.H"\n#include "Snapshot14.H"')
    call='pec_snapshot(m_fields,m_eb_update_E_fp,m_eb_update_B_fp,istep[0]);'
    if step:call='if (istep[0]==10) '+call
    code=code.replace(key,call+'\n        '+key)
    (out/f.name).write_text(code)
    obj=out/(f.name+'.o')
    print('compiling',name,flush=True)
    sp.run([link[0],*args,'-I'+str(here),'-I'+str(f.parent),'-o',str(obj),'-c',str(out/f.name)],check=True,cwd=old)
    objs.append(obj)
with tempfile.TemporaryDirectory(dir=out) as td:
    alt=Path(td)/'libpec.a'
    shutil.copyfile(old/archive,alt)
    sp.run(['ar','rs',str(alt),*map(str,objs)],check=True)
    for obj in objs:assert sp.check_output(['ar','p',str(alt),obj.name])==obj.read_bytes()
    link[link.index(archive)]=str(alt)
    link[link.index('-o')+1]=str(out/'pec14')
    sp.run(link,cwd=old,check=True)
print('READY')

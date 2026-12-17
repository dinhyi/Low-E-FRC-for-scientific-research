"""Reuse V5 CMake compile and link flags. No make in the reference build."""
from pathlib import Path
import shlex
import subprocess as sp
import sys
import tempfile
import shutil

old, src = map(Path, sys.argv[1:])
out = Path.cwd()
lib = old/"CMakeFiles/lib_3d.dir"
flags = dict(line.split(" = ", 1) for line in (lib/"flags.make").read_text().splitlines()
             if line.startswith("CXX_"))
args = sum((shlex.split(flags[k]) for k in ("CXX_DEFINES","CXX_INCLUDES","CXX_FLAGS")), [])
assert "-DWARPX_DIM_3D" in args and "-DAMREX_SPACEDIM=3" in args
link = shlex.split((old/"CMakeFiles/app_3d.dir/link.txt").read_text())
target = "HybridPICSolveE.cpp"
obj = target + ".o"
archive, = [word for word in link if word.startswith("lib/libwarpx.") and word.endswith(".a")]
assert sp.check_output(["ar", "t", old/archive], text=True).splitlines().count(obj)==1
assert not (out/"bin/warpx.3d").exists() and old != out
# Exercise the very same helper in a standalone CPU loop over all three Yee lattices.
cpp = Path(target).read_text()
start = cpp.index("// begin peripheral weight")
stop = cpp.index("// end peripheral weight")
test = Path(__file__).with_name("check.cpp").read_text().replace("/*WEIGHT*/",cpp[start:stop])
Path("check.cpp").write_text(test)
sp.run(["g++","-O2","-std=c++17","check.cpp","-o","check"],check=True)
sp.run(["./check"],check=True)
sp.run([link[0],*args,"-I"+str(src),"-o",obj,"-c",target],check=True)
# A disposable archive copy avoids duplicate device symbols with --whole-archive.
with tempfile.TemporaryDirectory(dir=out/"tmp") as tmp:
    alt = Path(tmp)/"libwarpx-local.a"
    shutil.copyfile(old/archive,alt)
    sp.run(["ar","rs",alt,obj],check=True)
    assert sp.check_output(["ar","p",alt,obj])==Path(obj).read_bytes()
    link[link.index(archive)]=str(alt)
    link[link.index("-o")+1]=str(out/"bin/warpx.3d")
    sp.run(link,cwd=old,check=True)

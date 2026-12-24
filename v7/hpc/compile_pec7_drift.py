"""Stage PEC7_DRIFT_V1 from a WarpX build. Run through build_pec7_drift.sh."""
from pathlib import Path
import shlex
import shutil
import subprocess as sp
import sys
import tempfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BUILD = ROOT / "build"
SOURCE = ROOT / "source/warpx-26.11/Source"
SNAP = ROOT / "experiments/14_v6_pec_e15_smoke/scripts"


def instrument(source, anchor, step):
    """Patch only the staged translation unit, failing closed on upstream drift."""
    code = source.read_text()
    include = '#include "WarpX.H"'
    loader = '#include "LowEFRC.H"'
    if code.count(anchor) != 1 or code.count(include) != 1:
        raise ValueError(f"unexpected snapshot anchor in {source}")
    if step == 0 and code.count(loader) != 1:
        raise ValueError(f"unexpected initialization hook in {source}")
    code = code.replace(loader, '#include "PEC7_DRIFT.H"')
    code = code.replace(include, include + '\n#include "Snapshot14.H"')
    call = "pec_snapshot(m_fields,m_eb_update_E_fp,m_eb_update_B_fp,istep[0]);"
    if step:
        call = f"if (istep[0]=={step}) " + call
    return code.replace(anchor, call + "\n        " + anchor)


def compile_drift(run):
    if run.parent != ROOT / "v7/build_drift":
        raise ValueError("expected a fresh run directory under v7/build_drift/")
    cmake = BUILD / "CMakeFiles"
    lines = (cmake / "lib_3d.dir/flags.make").read_text().splitlines()
    flags = dict(line.split(" = ", 1) for line in lines if line.startswith("CXX_"))
    args = [word for key in ("CXX_DEFINES", "CXX_INCLUDES", "CXX_FLAGS")
            for word in shlex.split(flags[key])]
    link = shlex.split((cmake / "app_3d.dir/link.txt").read_text())
    archive, = [word for word in link if word.startswith("lib/libwarpx.") and word.endswith(".a")]
    members = sp.check_output(["ar", "t", BUILD / archive], text=True).splitlines()
    if link.count("-o") != 1:
        raise ValueError("expected one CMake link output")
    with tempfile.TemporaryDirectory(dir=run) as tmp:
        stage = Path(tmp)
        objects = []
        for name, anchor, step in [
            ("Initialization/WarpXInitData.cpp", "multi_diags->FilterComputePackFlush(istep[0] - 1);", 0),
            ("Evolve/WarpXEvolve.cpp", "multi_diags->FilterComputePackFlush( step );", 10),
        ]:
            source = SOURCE / name
            obj = stage / (source.name + ".o")
            if members.count(obj.name) != 1:
                raise ValueError(f"expected one {obj.name} in {archive}")
            dst = stage / source.name
            dst.write_text(instrument(source, anchor, step))
            print("compiling", name, flush=True)
            sp.run([link[0], "-I" + str(HERE), "-I" + str(SNAP), *args, "-I" + str(source.parent),
                    "-o", obj, "-c", dst], check=True, cwd=BUILD)
            objects.append(obj)

        alt = stage / "libpec7_drift.a"
        shutil.copyfile(BUILD / archive, alt)
        sp.run(["ar", "rs", alt, *objects], check=True)
        for obj in objects:
            if sp.check_output(["ar", "p", alt, obj.name]) != obj.read_bytes():
                raise RuntimeError(f"archive replacement failed for {obj.name}")
        link[link.index(archive)] = str(alt)
        link[link.index("-o") + 1] = str(run / "pec7_drift")
        sp.run(link, cwd=BUILD, check=True)


if __name__ == "__main__":
    compile_drift(Path(sys.argv[1]).resolve())

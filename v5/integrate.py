"""Insert the Hill loader at WarpX 26.11's pre-E-solve hook in a dedicated tree."""
from pathlib import Path
from shutil import copyfile
import argparse

HERE = Path(__file__).resolve().parent
HEADER = '#include "LowEFRC.H"'
CALL = "        low_e_frc::initialize(m_fields, *mypc, Geom(0), finestLevel());"
POINT = '        ExecutePythonCallback("beforeInitEsolve");'
INCLUDE = '#include "Python/callbacks.H"'


def integrate(folder):
    target = folder.resolve()
    if target != (HERE.parent / "source" / "warpx-26.11").absolute():
        raise ValueError("Only modify the separate V5 source tree")
    cpp = target / "Source/Initialization/WarpXInitData.cpp"
    header = cpp.with_name("LowEFRC.H")
    if cpp.is_symlink() or header.is_symlink() or not cpp.resolve().is_relative_to(target):
        raise ValueError("Unexpected source link")
    text = cpp.read_text(encoding="utf-8")
    if text.count(POINT) != 1 or text.count(INCLUDE) != 1:
        raise ValueError("Expected the WarpX 26.11 initialization hook")
    if CALL not in text and HEADER not in text:
        text = text.replace(INCLUDE, INCLUDE+"\n"+HEADER).replace(POINT, POINT+"\n"+CALL)
    if (text.count(HEADER) != 1 or text.count(CALL) != 1 or POINT+"\n"+CALL not in text
            or text.index(CALL) >= text.index("multi_diags->FilterComputePackFlush(")):
        raise ValueError("Ambiguous or incomplete initialization hook")
    copyfile(HERE / "LowEFRC.H", header)
    cpp.write_text(text, encoding="utf-8", newline="\n")
    print("Installed Low-E FRC initialization in", cpp)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    integrate(parser.parse_args().source)

"""Build an offline V5 project archive from an explicit source list, without run data."""
from io import BytesIO
from pathlib import Path
import sys
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from linux_v4.package import SOURCES

FILES = [f"{folder}/{module}.py" for folder, modules in SOURCES.items()
         for module in modules.split()]
FILES += ["linux_v4/" + name for name in (
    "inputs", "compare.py", "check_diagnostics.py", "reference/hill112.json", "reference/hill112.npz")]
FILES += ["v5/" + name for name in (
    "LowEFRC.H", "env.sh", "integrate.py", "build.sh", "initial.py", "prepare.py",
    "submit.sbatch", "rank.sh", "verify.py", "reference112.csv", "grid_report.py",
    "field_peaks.py", "PARAMETERS.md", "parameters.csv", "README.md")]


def main():
    path = HERE / "runs" / "hill_hip.tgz"
    path.parent.mkdir(exist_ok=True)
    with tarfile.open(path, "w:gz") as archive:
        for name in FILES:
            source = ROOT / name
            data = source.read_bytes()
            if source.suffix != ".npz":
                data = data.replace(b"\r\n", b"\n")
            if source.suffix == ".py":
                compile(data, name, "exec")
            item = tarfile.TarInfo(name)
            item.size = len(data)
            item.mode = 0o700 if source.suffix in (".sh", ".sbatch") else 0o600
            archive.addfile(item, BytesIO(data))
    print(path, len(FILES), path.stat().st_size)


if __name__ == "__main__":
    main()

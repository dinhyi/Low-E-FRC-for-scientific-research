"""Build a portable archive for the single Linux replay. Exclude all run directories."""
from io import BytesIO
from pathlib import Path
import tarfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SOURCES = {
    "v1": "balance_scan diagnose experiment hill lattice plotfile prepare trace",
    "v2": "cases source_paths velocity",
    "v3": "azimuth compare equilibrium independent mesh reduce_run solver",
    "v4": "cases4 data extensions fixed_particles loading measure response rotated run wide",
}
FILES = [f"{version}/{module}.py" for version, modules in SOURCES.items()
         for module in modules.split()]
FILES += ["linux_v4/" + name for name in (
    "compare.py", "replay.py", "inputs", "submit.sbatch", "linux-64.lock",
    "reference/hill112.json", "reference/hill112.npz")]


def main():
    target = HERE / "runs" / "hill112.tgz"
    target.parent.mkdir(exist_ok=True)
    with tarfile.open(target, "w:gz") as archive:
        for name in FILES:
            source = ROOT / name
            data = source.read_bytes()
            if source.suffix != ".npz":
                data = data.replace(b"\r\n", b"\n")
            if source.suffix == ".py":
                compile(data, name, "exec")
            entry = tarfile.TarInfo(name)
            entry.size = len(data)
            entry.mode = 0o700 if name.endswith(".sbatch") else 0o600
            archive.addfile(entry, BytesIO(data))
    print(target, len(FILES), target.stat().st_size)


if __name__ == "__main__":
    main()

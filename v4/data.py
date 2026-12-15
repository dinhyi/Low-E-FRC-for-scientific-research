"""Keep the v3 data immutable. Read central cubes or full-resolution WarpX snapshots."""
import hashlib
from pathlib import Path
import numpy as np
from cases4 import ROOT, HERE, RUNS, OUT, Trial, plan
from plotfile import read_plot
from reduce_run import read, VARIABLES, inspect_log, write_csv, write_json

KEY_NS = (0,400,800,1200,1600)
WAVES = ("Bx","By","Bz","rho")


def directory(trial):
    return trial.parent() if trial.factor=="v3" else RUNS/trial.name


def file_hash(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def records(path):
    return {p.relative_to(path).as_posix(): [p.stat().st_size, file_hash(p)]
            for p in sorted(path.rglob("*")) if p.is_file()}


def region(n,half_box=.8):
    # Minimum 0.4 m sphere + 4 sigma (0.2 m) for Gaussian filter + trilinear support.
    dx = 2*half_box/n
    half = int(np.ceil(0.60/dx+1.5))
    if half>n//2:
        raise ValueError("Insufficient guard region")
    return slice(n//2-half,n//2+half)


def coordinates(trial):
    half_box = getattr(trial,"half_box",.8)
    return (np.arange(trial.cells)+.5)*(2*half_box/trial.cells)-half_box


def raw_frame(trial, ns, source, fields=WAVES):
    step = round(ns/trial.dt_ns)
    path = source/"fields"/f"step{step:06d}"
    i, t, xyz, f = read_plot(path,fields)
    n = trial.cells
    axis = coordinates(trial)
    if (i!=step or abs(t-ns*1.e-9)>1.e-16 or
        any(a.shape!=(n,) or not np.allclose(a,axis,rtol=1e-12,atol=1e-14) for a in xyz)):
        raise ArithmeticError(str(path))
    return xyz[0], f


def cube(trial, ns, source=None):
    part = region(trial.cells,getattr(trial,"half_box",.8))
    if source is not None or ns in KEY_NS or trial.factor=="v3":
        axis,f = raw_frame(trial,ns,directory(trial) if source is None else source)
        return axis[part],np.stack([f[key][part,part,part] for key in WAVES])
    path = directory(trial)/"cubes"/f"{ns:04d}.npy"
    data = np.load(path,allow_pickle=False)
    axis = coordinates(trial)[part]
    if data.shape != (4,)+(axis.size,)*3 or not np.isfinite(data).all() or data.dtype!=np.float64:
        raise ValueError(path)
    return axis,data

"""Prepare the V4 Hill equilibrium for an eight-block WarpX run without PyWarpX.

Each file is little-endian float64 in C order. For s = cells // 2 it contains
(9,s,s,s) staggered B, E, J_ext followed by (s,s,s,8,13) particle data.
At site 4*ix + 2*iy + iz, store one macro weight and the four signed velocity
triples in m/s. The reader recreates each partner with the opposite velocity.
"""
import argparse
from contextlib import ExitStack, chdir
from dataclasses import replace
from itertools import product
import json
from pathlib import Path
import shutil
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "v4"))
from cases4 import plan
from balance_scan import HALO, _correction, _deposit, magnetic_force
from experiment import make_density
from hill import Hill, Q
from lattice import lattice
from loading import inject_particles


BLOCKS = tuple(product(range(2), repeat=3))
BYTES_PER_CELL = (9 + 8 * 13) * 8


def refined_density(model, cells):
    """Same periodic Poisson correction as v1, extended past its 112-cell cap."""
    dx = 2 * model.half_box / cells
    axis = np.arange(-cells // 2 - HALO, cells // 2 + HALO) * dx
    magnetic, force = magnetic_force(model, np.ix_(axis, axis, axis), dx)
    del magnetic
    interior = (slice(HALO, -HALO),) * 3
    force = [component[interior].copy() for component in force]
    divergence = sum((f - np.roll(f, 1, axis=i)) / dx for i, f in enumerate(force))
    del force
    symbol = -4 * np.sin(np.pi * np.arange(cells) / cells) ** 2 / dx**2
    eigenvalues = sum(np.ix_(symbol, symbol, symbol))
    eigenvalues[0, 0, 0] = 1.
    target = np.fft.ifftn(np.fft.fftn(divergence) / eigenvalues).real / (Q * (model.ti + model.te))
    del divergence, eigenvalues
    sites = (np.arange(2 * cells) + .5) * dx / 2 - model.half_box
    x, y, z = np.ix_(sites, sites, sites)
    density = model.density(np.hypot(x, y), z)
    deposited = _deposit(density, 2)
    target += deposited.mean() - target.mean()
    density += _correction(target - deposited, 2)
    if (not np.isfinite(density).all() or density.min() < .5 * model.bg
            or np.max(np.abs(_deposit(density, 2) - target)) > 1.e-11 * model.peak):
        raise ArithmeticError("Refined Hill density failed the positivity or deposition check")
    return density


def write_fields(streams, fields, cells):
    size = cells // 2
    for vector in fields:
        for component in vector:
            if component.shape != (cells,) * 3 or not np.isfinite(component).all():
                raise ValueError("Invalid staggered field")
            for block, stream in streams.items():
                region = tuple(slice(i * size, (i + 1) * size) for i in block)
                np.ascontiguousarray(component[region], dtype="<f8").tofile(stream)


class ParticleWriter:
    """Consume v4/loading.py slabs in their original order without a full particle array."""

    def __init__(self, streams, cells, model):
        self.streams = streams
        self.cells = cells
        self.next_x = 0
        self.sites = -model.half_box + (np.arange(2 * cells) + .5) * (model.half_box / cells)

    def add_particles(self, *, x, y, z, ux, uy, uz, w):
        n = self.cells
        planes, remainder = divmod(w.size, n * n * 64)
        start = self.next_x
        stop = start + planes
        if remainder or planes == 0 or stop > n:
            raise ValueError("Expected complete planes of cells")
        axes = np.ix_(self.sites[2 * start:2 * stop], self.sites, self.sites)
        for coord, expected in zip((x, y, z), axes):
            if not np.all(coord.reshape(2 * planes, 2 * n, 2 * n, 8) == expected[..., None]):
                raise ValueError("Unexpected subcell position or particle order")
        weights = w.reshape(-1, 8)
        if not np.all(weights > 0) or not np.all(weights == weights[:, :1]):
            raise ValueError("All eight particles at a site must have equal positive weights")
        records = np.empty((w.size // 8, 13), dtype="<f8")
        records[:, 0] = weights[:, 0]
        for i, velocity in enumerate((ux, uy, uz)):
            if not np.array_equal(velocity[::2], -velocity[1::2]):
                raise ValueError("Expected opposite proper velocities within each pair")
            records[:, 1+i::3] = velocity[::2].reshape(-1, 4)
        if not np.isfinite(records).all():
            raise ValueError("Nonfinite particle data")

        # Move the three subcell bits behind all cell indices, keeping z fastest.
        reordered = records.reshape(planes, 2, n, 2, n, 2, 13).transpose(0, 2, 4, 1, 3, 5, 6)
        size = n // 2
        for (bx, by, bz), stream in self.streams.items():
            lo, hi = max(start, bx * size), min(stop, (bx + 1) * size)
            if lo < hi:
                block = reordered[lo-start:hi-start, by*size:(by+1)*size, bz*size:(bz+1)*size]
                np.ascontiguousarray(block).tofile(stream)
        self.next_x = stop


def generate(cells, out):
    """Write a fresh directory. Publish ready.txt only after closing and checking all files."""
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    if shutil.disk_usage(out).free < cells**3 * BYTES_PER_CELL + 1_000_000:
        raise OSError("Insufficient space for eight Hill blocks")
    model = Hill()
    trial = replace(plan()["hill112"], cells=cells, name=f"hill{cells}")
    case = trial.case()
    density = make_density(case) if cells <= 112 else refined_density(model, cells)
    names = {idx: out / "block_{}{}{}.bin".format(*idx) for idx in BLOCKS}
    # V4's loader writes its particle moments to loading.json in the current directory.
    with chdir(out), ExitStack() as stack:
        streams = {idx: stack.enter_context(path.open("xb")) for idx, path in names.items()}
        write_fields(streams, lattice(model, case, density), cells)
        writer = ParticleWriter(streams, cells, model)
        inject_particles(writer, trial, density)
    expected_size = BYTES_PER_CELL * (cells // 2)**3
    if writer.next_x != cells or any(path.stat().st_size != expected_size for path in names.values()):
        raise IOError("Incomplete block files")
    load = json.loads((out / "loading.json").read_text(encoding="utf-8"))
    if (load["particles"] != cells**3 * 64
            or not np.isclose(load["kinetic_eV"], model.ti, atol=1.e-7, rtol=0.)
            or np.linalg.norm(load["bulk_proper_ms"]) > 1.e-7
            or not np.isclose(load["weight"], density.sum() * (model.half_box / cells)**3, rtol=1.e-12)):
        raise ArithmeticError("Inconsistent proton loading")
    (out / "ready.txt").write_text(f"{cells}\n", encoding="ascii", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, choices=(112, 160), required=True)
    parser.add_argument("--out", type=Path, default=Path("initial"))
    args = parser.parse_args()
    generate(args.cells, args.out)
    print(f"Prepared {args.cells}^3 cells and {args.cells**3 * 64} protons in {args.out}")

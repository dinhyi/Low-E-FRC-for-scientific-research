"""Quiet loading for the 40^3, 64-particle comparisons, with local weighted moments."""
from pathlib import Path

import numpy as np

from cases import BASE
from experiment import write_json
from hill import Hill, MP, Q


def to_cells(array):
    """(2N,2N,2N,pairs,...) -> (N^3,8*pairs,...) in physical cell order."""
    n = array.shape[0]//2
    extra = array.shape[4:]
    ordered = array.reshape(n, 2, n, 2, n, 2, -1, *extra)
    return np.moveaxis(ordered, (0, 2, 4), (0, 1, 2)).reshape(n**3, -1, *extra)


def from_cells(array, n, pairs):
    extra = array.shape[2:]
    ordered = array.reshape(n, n, n, 2, 2, 2, pairs, *extra)
    return np.moveaxis(ordered, (0, 1, 2), (0, 2, 4)).reshape((2*n,)*3+(pairs,)+extra)


def sample(case):
    # Reproduce experiment.add_protons RNG order exactly for the paired control.
    n = case.cells
    if n != 40 or case.pairs != 4:
        raise ValueError("The marginal correction is calibrated for 32 velocity pairs per cell")
    rng = np.random.default_rng(case.seed)
    block = max(1, 1_800_000 // (2 * case.pairs * (2*n)**2))
    raw = np.empty((2*n, 2*n, 2*n, case.pairs, 3))
    for i in range(0, 2*n, block):
        for k in range(3):
            u = raw[i:i+block, ..., k]
            u[:] = rng.standard_normal(u.shape)
    return raw


def match(raw, density, radial):
    """Set weighted covariance to I using a symmetric transformation in each cell."""
    weights = to_cells(np.broadcast_to(density[..., None], raw.shape[:-1]))
    weights = weights / weights.sum(axis=1, keepdims=True)
    u = to_cells(raw).copy()
    if radial is not None:
        v2 = np.sum(u**2, axis=2)
        a, b = radial
        u *= (1 + a*(v2-5) + b*(v2**2-14*v2+35))[..., None]
    tensor = u.swapaxes(1, 2) @ (weights[..., None] * u)
    val, vec = np.linalg.eigh(tensor)
    if val.min() < 1.e-8:
        raise ValueError("Singular local temperature tensor")
    inverse_root = (vec / np.sqrt(val[:, None, :])) @ vec.swapaxes(1, 2)
    corrected = u @ inverse_root
    return from_cells(corrected, density.shape[0]//2, raw.shape[-2])


# From a separate draw (seed 271828), never fitted to the evolving fields.
RADIAL = (0.01327319, 0.00085672)


def matched_protons(pc, case, density):
    """Keep the positions, weight, injection order and Gaussian draw of v1."""
    m = Hill()
    n = case.cells
    dx = 2*m.half_box/n
    axis = -m.half_box + (np.arange(2*n)+.5)*(dx/2)
    u = match(sample(case), density, RADIAL)
    sigma = np.sqrt(m.ti*Q/MP)
    pairs = case.pairs
    chunk = max(1, 1_800_000//(2*pairs*(2*n)**2))
    weight = energy = 0.
    bulk = np.zeros(3)
    number = 0
    if density.min() < .6*m.bg:
        raise ValueError("Insufficient minimum density")
    for i in range(0, 2*n, chunk):
        grids = np.meshgrid(axis[i:i+chunk], axis, axis, indexing="ij")
        x, y, z = [np.repeat(a.ravel(), 2*pairs) for a in grids]
        w = np.repeat(density[i:i+chunk].ravel()*(dx/2)**3/(2*pairs), 2*pairs)
        velocity = np.empty((3, w.size))
        velocity[:, 0::2] = sigma*u[i:i+chunk].reshape(-1,3).T
        velocity[:, 1::2] = -velocity[:, 0::2]
        weight += w.sum()
        energy += (velocity**2 * w).sum()
        bulk += (velocity * w).sum(axis=1)
        number += len(w)
        pc.add_particles(x=x, y=y, z=z, ux=velocity[0], uy=velocity[1], uz=velocity[2], w=w)
    thermal = energy/weight*MP/(3*Q)
    if abs(thermal - m.ti) > 1.e-8 or np.linalg.norm(bulk/weight) > 1.e-8:
        raise ValueError("Temperature or current mismatch")
    write_json(Path("loading.json"), dict(weight=weight, bulk_proper_ms=(bulk/weight).tolist(),
               kinetic_eV=thermal, particles=number, radial=list(RADIAL)))


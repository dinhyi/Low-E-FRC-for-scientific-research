"""Frozen shared dataclasses and path constants for Exp 25 & Exp 26 on V7-SW."""
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .legacy import ROOT

EXP25 = ROOT / 'experiments' / '25_v7_sw_linear_verification'
EXP26 = ROOT / 'experiments' / '26_v7_sw_lifetime_8us'


@dataclass(frozen=True)
class ModeData:
    """Reconstructed cylindrical Q2 linear MHD eigenmode on a V7 baseline."""
    n: int
    parity: str          # 'even' or 'odd'
    wall_bc: str         # 'tied' or 'slip'
    closure: str         # 'std' or 'eff'
    nr: int
    nz: int
    gamma_tau: float
    gamma_us: float      # us^-1
    tau_us: float
    rw_m: float
    lz_m: float
    x: np.ndarray        # Q2 displacement DOF vector (normalized by mass matrix)
    baseline_sha: str


@dataclass(frozen=True)
class SeedSpec:
    """Specification of a divergence-free velocity perturbation seed."""
    case: str            # e.g. 'C0', 'C1', ..., 'M3p', 'M1p', 'M2p'
    n: int               # 0 for unperturbed, 1..4 for perturbed
    parity: str          # 'even' or 'odd'
    kind: str            # 'zero', 'analytical', or 'mode_informed'
    epsilon: float       # dimensionless RMS amplitude in units of V_A (0.0, 0.001, 0.002)
    polarity: int        # 0, +1, or -1
    alpha_deg: float = 0.0
    fit_path: str = ''   # optional JSON/NPZ path for frozen constrained mode-informed seed


@dataclass(frozen=True)
class RunSpec:
    """Unified runtime and diagnostic schedule for Exp 25 / Exp 26 WarpX runs."""
    case: str
    experiment: int      # 25 or 26
    baseline: str        # 'V7-SW'
    loader: str          # 'pec14' or 'pec7_drift'
    nsteps: int          # 4800 (2.4 us) or 16000 (8.0 us)
    snapshot_stride: int # 400 (0.20 us) for Exp 25; 500 (0.25 us) for Exp 26
    monitor_stride: int  # 100 steps
    walltime: str        # e.g. '00:50:00' or '02:15:00'
    seed: SeedSpec | None = None
    extra_fields: tuple[str, ...] = field(default_factory=lambda: (
        'rho', 'Ex', 'Ey', 'Ez', 'Bx', 'By', 'Bz', 'T_proton', 'divB'
    ))

    @property
    def snapshot_steps(self) -> tuple[int, ...]:
        return tuple(range(0, self.nsteps + 1, self.snapshot_stride))

    @property
    def monitor_steps(self) -> tuple[int, ...]:
        return tuple(range(0, self.nsteps + 1, self.monitor_stride))

"""Extra tests for grid direction, boundary distance and the response to a small seed."""
from dataclasses import dataclass
from cases4 import Trial, plan as controls
from rotated import basis
from wide import Wide, wide_trials
from response import Perturbation, response_tests
from fixed_particles import fixed_trials


@dataclass(frozen=True)
class Direction(Trial):
    orientation: str = "body"


@dataclass(frozen=True)
class Spread(Trial):
    method: str = "spread"
    fixed_low: float = .135


@dataclass(frozen=True)
class ResampledSites(Trial):
    method: str = "jitter"
    position_seed: int = 49979687


@dataclass(frozen=True)
class ThreadRepeat(Trial):
    threads: int = 8


@dataclass(frozen=True)
class BodyProbe(Direction,Perturbation):
    """Rotate both the equilibrium and the signed density perturbation."""


def body_probes():
    tests = {}
    for n in (64,80):
        for wave in ("cos","sin"):
            for sign,tail in ((1,"plus"),(-1,"minus")):
                name = f"smooth{n}_body_{wave}_{tail}"
                tests[name] = BodyProbe(name,"smooth","controlled_n4",cells=n,wave=wave,sign=sign)
    return tests


def plan():
    tests = controls()
    for profile in ("smooth","hill"):
        name = profile+"_spread"
        tests[name] = Spread(name,profile,"spacing")
        name = profile+"_jitter2"
        tests[name] = ResampledSites(name,profile,"position_seed")
        name = profile+"_threads8"
        tests[name] = ThreadRepeat(name,profile,"threads")
        for n in (64,80,96):
            name = f"{profile}{n}_body"
            tests[name] = Direction(name,profile,"orientation",cells=n)
    tests.update(wide_trials())
    tests.update(fixed_trials())
    tests.update(response_tests())
    tests.update(body_probes())
    return tests


def rotation(trial):
    tag = getattr(trial,"orientation","z")
    return basis(tag) if tag!="z" else None

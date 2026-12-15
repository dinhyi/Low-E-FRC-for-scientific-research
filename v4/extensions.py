"""Axis tests. The density, magnetic flux and all external currents turn together."""
from dataclasses import dataclass
from cases4 import Trial, plan as controls
from rotated import basis


@dataclass(frozen=True)
class Direction(Trial):
    orientation: str = "body"


def plan():
    tests = controls()
    for profile in ("smooth","hill"):
        for n in (64,80,96):
            name = f"{profile}{n}_body"
            tests[name] = Direction(name,profile,"orientation",cells=n)
    return tests


def rotation(trial):
    return basis(trial.orientation) if isinstance(trial,Direction) else None

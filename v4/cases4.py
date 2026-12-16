"""Fixed plan, single-factor comparisons against the two v3 references."""
from dataclasses import dataclass
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RUNS = HERE/"runs"
OUT = HERE/"analysis"
sys.path[:0] = [str(ROOT/"v3"), str(ROOT/"v2"), str(ROOT/"v1")]

from experiment import Case


@dataclass(frozen=True)
class Trial:
    name: str
    profile: str
    factor: str
    cells: int = 96
    seed: int = 17
    dt_ns: float = 1.
    sub: int = 4
    method: str = "matched"
    duration_ns: int = 1600
    sample_ns: int = 20

    def case(self):
        return Case(name=self.name, cells=self.cells, pairs=4, seed=self.seed, dt_ns=self.dt_ns,
                    sub=self.sub, duration_ns=self.duration_ns,
                    sample_ns=self.sample_ns, balance="poisson")

    def parent(self):
        return ROOT/"v3"/"runs"/(self.profile+"96_1600")


def plan():
    trials = []
    for p in ("smooth", "hill"):
        trials.append(Trial(p+"96_1600", p, "v3"))
        for n in (64, 80, 112):
            trials.append(Trial(p+str(n), p, "grid", cells=n))
        trials.append(Trial(p+"_half", p, "time", dt_ns=0.5))
        trials.append(Trial(p+"_half_2", p, "time_fixed_magnetic", dt_ns=0.5, sub=2))
        for seed in (53, 101):
            trials.append(Trial(p+"_seed"+str(seed), p, "seed", seed=seed))
        trials.append(Trial(p+"_paired", p, "velocity", method="paired"))
        trials.append(Trial(p+"_jitter", p, "position", method="jitter"))
    return {t.name:t for t in trials}

"""Fixed comparisons. Read the first study from the v1 directory."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
V1 = BASE / "v1"
RUNS = HERE / "runs"
sys.path.insert(0, str(V1))
from experiment import Case


def control(name, n, ppc, duration, substeps, seed=17):
    if ppc % 16:
        raise ValueError("Eight positions per cell and opposite pairs are required")
    return Case(name=name, cells=n, pairs=ppc//16, seed=seed, duration_ns=duration,
                sample_ns=20, dt_ns=1.0, sub=substeps, balance="poisson")


# The new loader has the same six-dimensional units and particle count as paired.
def plan():
    jobs = {}
    for seed in (17, 53):
        for ppc in (32, 64):
            if seed == 53 and ppc == 32:
                continue
            name = f"grid40_p{ppc}_s{seed}"
            jobs[name] = (control(name, 40, ppc, 1600, 2, seed), "paired")
            if ppc == 64:
                name += "_matched"
                jobs[name] = (control(name, 40, ppc, 1600, 2, seed), "matched")
    name = "grid40_p128_s17"
    jobs[name] = (control(name, 40, 128, 600, 2), "paired")
    for n in (96, 112):
        name = f"grid{n}_p16_s17"
        jobs[name] = (control(name, n, 16, 120, 4), "paired")
    name = "grid96_p64_s17_matched"
    jobs[name] = (control(name, 96, 64, 120, 4), "matched")
    return jobs


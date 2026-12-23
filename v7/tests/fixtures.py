"""Fresh small cases; no caches or file-backed fixtures."""
from v7.equilibrium import solve
from v7.pressure import HillLaw, SmoothSOLLaw


def hill():
    return solve(.460, 1.5, HillLaw(), 80)


def smooth():
    return solve(.460, 1.5, SmoothSOLLaw(.70), 80)

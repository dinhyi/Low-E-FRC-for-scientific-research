"""A second grid test with the 96³ samples on the 64³ mesh.

Each particle keeps its position and velocity. Only weights change, by the
least-squares correction that reproduces the original coarse nodal density.
The resulting cell temperature need not be uniform on the new mesh.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np

from cases4 import Trial, plan
from hill import Q, MP
from balance_scan import _deposit, _correction, average
from equilibrium import Smooth
from mesh import load_arrays
from lattice import cell_fields
from experiment import make_density,write_json
from plotfile import read_plot
from velocity import matched_protons
from reduce_run import read


@dataclass(frozen=True)
class FixedParticles(Trial):
    cells: int = 64
    method: str = "matched96"
    ppc: int = 216


def fixed_trials():
    trials = [FixedParticles(profile+"64_same_particles",profile,"particle_number")
              for profile in ("hill","smooth")]
    return {t.name:t for t in trials}


def reweight(t,density):
    ref = plan()[t.profile+"96_1600"]
    if t.profile=="smooth":
        original = load_arrays(Smooth(),ref.cells)[0]
    else:
        original = make_density(ref.case())
    target = _deposit(density,2)
    revised = original + _correction(target-_deposit(original,3),3)
    error = np.max(abs(_deposit(revised,3)/target-1))
    if error>1.e-12 or revised.min()<=0:
        raise ArithmeticError((error,revised.min()))
    return ref,original,revised


class Reweighted:
    """Keep all six coordinate arrays from the existing fine-grid injector."""
    def __init__(self,pc,density):
        self.pc = pc
        self.site_density = density.ravel()
        self.first = 0
        self.accum = np.zeros(4)
        self.bulk = np.zeros(3)

    def add_particles(self,*,x,y,z,ux,uy,uz,w):
        last = self.first+len(w)//8
        updated = np.repeat(self.site_density[self.first:last]*(1.6/192)**3/8,8)
        self.first = last
        self.accum[0] += updated.sum()
        self.accum[1] += ((ux*ux+uy*uy+uz*uz)*updated).sum()
        self.accum[2] += abs(w-updated).sum()
        self.accum[3] = max(self.accum[3],abs(updated/w-1).max())
        self.bulk += [np.sum(v*updated) for v in (ux,uy,uz)]
        self.pc.add_particles(x=x,y=y,z=z,ux=ux,uy=uy,uz=uz,w=updated)


def inject_fixed(pc,t,density):
    ref,original,revised = reweight(t,density)
    wrapper = Reweighted(pc,revised)
    matched_protons(wrapper,ref.case(),original)
    baseline = read(Path("loading.json"))
    if baseline!=read(t.parent()/"loading.json") or wrapper.first!=192**3:
        raise ValueError("Expected original 96³ phase-space sample")
    total,energy,change,maximum = wrapper.accum
    write_json(Path("loading.json"),dict(weight=total,particles=wrapper.first*8,
        bulk_proper_ms=(wrapper.bulk/total).tolist(),kinetic_eV=energy/total*MP/(3*Q),
        weight_L1_fraction=change/baseline["weight"],max_relative_weight_change=maximum,
        sample96=baseline))


def check_start(t,density,fields):
    # Charge and EM targets are those of the *coarse* trial. Velocities were
    # matched on the fine grid, so record the coarse cell scatter separately.
    i,time,axes,d = read_plot(Path("fields/step000000"),"rho Bx By Bz Ex Ey Ez T_proton divB".split())
    target = cell_fields(fields)
    rho = _deposit(density,2)
    for k in range(3):
        rho = average(rho,k,1)
    berr = max(abs(d["B"+k]-target["B"+k]).max() for k in "xyz")
    eerr = max(abs(d["E"+k]-target["E"+k]).max() for k in "xyz")
    nerr = abs(d["rho"]/(Q*rho)-1).max()
    load = read(Path("loading.json"))
    temp = d["T_proton"]
    if (i!=0 or time!=0 or berr>1.e-10 or eerr>1.e-6 or nerr>1.e-10 or
            np.linalg.norm(load["bulk_proper_ms"])>1.e-7 or load["particles"]!=t.cells**3*t.ppc or
            abs(load["kinetic_eV"]-750)>.1 or temp.min()<=0 or not np.isfinite(temp).all()):
        raise ValueError((berr,eerr,nerr,load))
    write_json(Path("startup.json"),dict(max_B_error_T=berr,max_E_error_Vm=eerr,
                max_relative_n_error=nerr,max_Ti_error_eV=abs(temp-750.).max(),
                rms_Ti_error_eV=np.sqrt(np.mean((temp-750.)**2)),max_divB_Tpm=abs(d["divB"]).max()))


if __name__=="__main__":
    for t in fixed_trials().values():
        base = load_arrays(Smooth(),64)[0] if t.profile=="smooth" else make_density(t.case())
        ref,original,revised = reweight(t,base)
        print(t.name,"weight difference L1",abs(revised-original).sum()/original.sum(),
              "max relative change",abs(revised/original-1).max(),flush=True)

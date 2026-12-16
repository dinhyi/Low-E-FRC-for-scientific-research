"""Check actual fields, temperatures and ion kinetic energy, independent of the loader."""
import numpy as np

from cases4 import OUT
from data import directory, raw_frame, write_csv
from extensions import plan
from hill import Q


def solve(t, ref):
    folder = directory(t)
    initial = raw_frame(t,0,folder,"rho Bx By Bz Ex Ey Ez T_proton".split())[1]
    temp = initial["T_proton"]
    charge = initial["rho"]
    values = {}
    if ref is not None:
        # Compare the first output rather than the intended targets.
        for prefix,tol in (("B",1.e-12),("E",1.e-7)):
            delta = max(np.max(abs(initial[prefix+i]-ref[prefix+i])) for i in "xyz")
            if delta>tol:
                raise ArithmeticError((t.name,prefix,delta))
            values["B0_max_diff_T" if prefix=="B" else "E0_max_diff_Vm"] = delta
        values["density_max_relative_difference"] = np.max(abs(charge/ref["rho"]-1.))
        if values["density_max_relative_difference"]>1.e-10:
            raise ArithmeticError("Density changed: "+t.name)
    diags = folder/"diags"/"reducedfiles"
    k = np.loadtxt(diags/"energy.txt")
    count = np.loadtxt(diags/"count.txt")
    if len(k)!=81 or not np.all(np.isfinite(k)) or not np.all(np.diff(k[:,0])>0):
        raise ValueError(t.name)
    np.testing.assert_allclose(k[:,1]*1.e9,np.arange(0,1601,20),atol=1.e-8,rtol=0)
    weight = count[k[:,0].astype(int),4]
    np.testing.assert_allclose(weight[0],charge.sum()*(1.6/t.cells)**3/Q,rtol=1.e-10)
    energy_change = 100*(k[:,2]/k[0,2]-1.)
    results = dict(case=t.name,reference=t.profile+("64" if t.cells==64 else "96_1600"),
        Ti0_mean_by_charge_eV=np.average(temp,weights=charge),
        Ti0_cell_rms_error_eV=np.sqrt(np.mean((temp-750.)**2)),
        Ti0_cell_std_eV=np.std(temp),Ti0_cell_min_eV=temp.min(),Ti0_cell_max_eV=temp.max(),
        initial_ion_kinetic_J=k[0,2],kinetic_end_change_pct=energy_change[-1],
        kinetic_max_absolute_change_pct=abs(energy_change).max(),**values)
    return initial,results


if __name__=="__main__":
    table = []
    for profile in ("hill","smooth"):
        for group in (("96_1600","_half","_half_2","_seed53","_seed101","_paired","_spread","_jitter","_jitter2","_threads8"),
                      ("64","64_same_particles")):
            base = None
            for suffix in group:
                t = plan()[profile+suffix]
                if not (OUT/t.name/"modes.npz").exists():
                    if suffix==group[0]:
                        raise ValueError("Missing reference")
                    continue
                field,record = solve(t,base)
                if base is None:
                    base = field
                    record.update(B0_max_diff_T=0.,E0_max_diff_Vm=0.,density_max_relative_difference=0.)
                del field
                table.append(record)
    write_csv(OUT/"loading_state.csv",table)
    print("Actual initial charge, B, E and ion temperature checked for",len(table),"trials")

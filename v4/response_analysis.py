"""Separate common evolution from the odd and even response to a signed density change."""
import numpy as np
from cases4 import OUT
from extensions import plan,rotation
from compare4 import load,overlap
from data import cube,write_csv
from measure import FieldSpace, smooth, squared


def start_density4(trial):
    axis,f = cube(trial,0)
    space = FieldSpace(axis,rotation=rotation(trial))
    n0 = space.scalar(smooth(f[3:4],space.d,50)[0])
    return np.fft.rfft(n0,axis=-1,norm="forward")[...,4]


def amplitude(v,weights,scale):
    return np.asarray([100*np.sqrt(2*squared(frame,weights)/scale) for frame in v])


def response(trial):
    name = trial.name.split("_"+trial.wave+"_")[0]
    if name in ("smooth96","hill96"):
        name += "_1600"
    ref = load(plan()[name])
    # Both signs use one shared reference norm. The initial B is exactly common.
    plus = load(trial)
    minus = load(plan()[trial.name.replace("_plus","_minus")])
    if max(abs(plus.normB/ref.normB-1),abs(minus.normB/ref.normB-1))>1.e-12:
        raise ArithmeticError("Initial magnetic field mismatch")
    nref = ref.n + start_density4(ref.trial)
    n1 = plus.n + start_density4(plus.trial)
    n2 = minus.n + start_density4(minus.trial)
    # +/- response is the odd part of the dynamics. The sum tests the even part.
    db = (plus.b-minus.b)/2
    dn = (n1-n2)/2
    even_b = (plus.b+minus.b)/2-ref.b
    even_n = (n1+n2)/2-nref
    ab = amplitude(db,ref.w,ref.normB)
    an = amplitude(dn,ref.w,ref.normN)
    bzero = amplitude(ref.b,ref.w,ref.normB)
    nzero = amplitude(ref.n,ref.w,ref.normN)
    eb = amplitude(even_b,ref.w,ref.normB)
    en = amplitude(even_n,ref.w,ref.normN)
    if en[0]>1.e-9 or ab[0]>1.e-9 or an[0]<1.e-4:
        raise ArithmeticError((en[0],ab[0],an[0]))
    result = []
    for j,t in enumerate(ref.t):
        alignment = overlap(ref.b[j],db[j],ref.w) if t else None
        result.append(dict(case=name,phase=trial.wave,input_pct=100*trial.amplitude,time_ns=int(t),
                    B4_ref_pct=bzero[j],B4_response_pct=ab[j],B4_even_pct=eb[j],
                    N4_ref_change_pct=nzero[j],N4_response_pct=an[j],N4_even_pct=en[j],
                    N4_gain=an[j]/an[0],B4_relative_to_input=ab[j]/an[0],
                    B4_even_over_response=eb[j]/ab[j] if ab[j]>0 else None,
                    N4_even_over_response=en[j]/an[j] if an[j]>0 else None,
                    B4_alignment=alignment["cosine"] if t else None,
                    B4_pattern_overlap=alignment["overlap"] if t else None))
    return result,db,dn,ref.w


def response_comparison(fields,comparisons):
    """Compare odd fields per unit of the measured, smoothed initial density change."""
    records = []
    for first,second in comparisons:
        for wave in ("sin","cos"):
            records.extend(compare_fields(fields,first,second,wave))
    return records


def compare_fields(fields,first,second,wave):
    base = (first,wave,.01)
    test = (second,wave,.01)
    if not all(key in fields for key in (base,test)):
        return
    b1,n1,w = fields[base]
    b2,n2,w2 = fields[test]
    np.testing.assert_array_equal(w,w2)
    ref_scale = np.sqrt(squared(n1[0],w))
    test_scale = np.sqrt(squared(n2[0],w))
    # Same cylindrical volume, same units. Retain phase in the difference.
    ratio = ref_scale/test_scale
    for j in range(len(b1)):
        nc = overlap(n1[j],n2[j]*ratio,w)
        bc = overlap(b1[j],b2[j]*ratio,w) if j else {}
        yield dict(reference=first,test=second,phase=wave,input_pct=1.,time_ns=20*j,
              initial_density_norm_ratio=1./ratio,
              N_change_pct=nc["relative_difference_pct"],N_cosine=nc["cosine"],
              N_angle_deg=nc["shift_deg"],
              B_change_pct=bc.get("relative_difference_pct"),B_cosine=bc.get("cosine"),
              B_angle_deg=bc.get("shift_deg"))


def compare():
    table,phases,fields = [],[],{}
    scales = []
    for trial in plan().values():
        if trial.factor!="controlled_n4" or trial.sign < 0:
            continue
        other = trial.name.replace("_plus","_minus")
        if not all((OUT/t/"modes.npz").exists() for t in (trial.name,other)):
            continue
        result,b,n,w = response(trial)
        print(trial.name,"N4 gain",round(result[-1]["N4_gain"],3),"B4 %",round(result[-1]["B4_response_pct"],4),
              "even/B",round(result[-1]["B4_even_over_response"],3))
        table.extend(result)
        name = result[0]["case"]
        fields[name,trial.wave,trial.amplitude] = b,n,w
    for (name,wave,amp),(b,n,w) in fields.items():
        if amp==.01 or (name,wave,.01) not in fields:
            continue
        ref_b,ref_n,_ = fields[name,wave,.01]
        for j in range(1,len(b)):
            fit_b = overlap(ref_b[j],b[j]*(.01/amp),w)
            fit_n = overlap(ref_n[j],n[j]*(.01/amp),w)
            scales.append(dict(case=name,phase=wave,input_pct=100*amp,time_ns=20*j,
                B_normalized_difference_pct=fit_b["relative_difference_pct"],
                B_overlap=fit_b["overlap"],B_angle_deg=fit_b["shift_deg"],
                N_normalized_difference_pct=fit_n["relative_difference_pct"],
                N_overlap=fit_n["overlap"],N_angle_deg=fit_n["shift_deg"]))
    names = sorted({(key[0],key[2]) for key in fields})
    for name,amp in names:
        if not all((name,q,amp) in fields for q in ("sin","cos")):
            continue
        b1,n1,w = fields[name,"cos",amp]
        b2,n2,_ = fields[name,"sin",amp]
        for j in range(1,len(b1)):
            pattern = overlap(b1[j],b2[j],w)
            phases.append(dict(case=name,input_pct=100*amp,time_ns=j*20,**pattern,
                           N4_shift_deg=overlap(n1[j],n2[j],w)["shift_deg"]))
    if table:
        write_csv(OUT/"response.csv",table)
    if phases:
        write_csv(OUT/"response_phases.csv",phases)
    if scales:
        write_csv(OUT/"response_scales.csv",scales)
    grids = response_comparison(fields,[("smooth64","smooth80"),("smooth64_body","smooth80_body")])
    if grids:
        write_csv(OUT/"response_grids.csv",grids)
    orientations = response_comparison(fields,[("smooth64","smooth64_body"),("smooth80","smooth80_body")])
    if orientations:
        write_csv(OUT/"response_axes.csv",orientations)


if __name__=="__main__":
    compare()

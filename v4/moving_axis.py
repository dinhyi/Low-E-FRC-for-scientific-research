"""Compare fixed-axis and density-following measurements of the same 3D vector field."""
import argparse
import numpy as np

from cases4 import OUT
from extensions import plan
from rotated import basis
from hill import Hill, Q
from measure import FieldSpace, smooth
from compare4 import load, overlap
from data import KEY_NS, cube, write_csv


def follow_axis(axis, density, original):
    """Use the same signed, background-subtracted density and radius as diagnose.shape."""
    model = Hill()
    x,y,z = np.ix_(axis,axis,axis)
    mask = x*x+y*y+z*z < (1.1*model.radius)**2
    xyz = np.stack([a[mask] for a in np.broadcast_arrays(x,y,z)])
    weight = density[mask]-model.bg
    weight /= weight.sum()
    center = xyz@weight
    xyz -= center[:,None]
    values,vectors = np.linalg.eigh((xyz*weight)@xyz.T)
    initial = original[:,2]
    direction = vectors[:,0]
    if initial@direction<0.:
        direction = -direction
    if values[1]-values[0]<1.e-3:
        raise ArithmeticError("Small principal-axis gap")
    # Shortest rotation from the old direction to the new one. No arbitrary
    # rotation about the new axis is introduced by the other eigenvectors.
    a,b,c = np.cross(initial,direction)
    spin = np.array([[0,-c,b],[c,0,-a],[-b,a,0]])
    rotation = (np.eye(3) + spin + spin@spin/(1+initial@direction)) @ original
    np.testing.assert_allclose(rotation[:,2],direction,atol=1.e-12)
    np.testing.assert_allclose(rotation.T@rotation,np.eye(3),atol=1.e-12)
    tilt = np.degrees(np.arctan2(np.linalg.norm([a,b,c]),initial@direction))
    return center,rotation,tilt,values[1]-values[0]


def following_frame(axis,center,rotation):
    space = FieldSpace(axis,rotation=rotation)
    space.samples.index += center[:,None,None,None]/space.d
    lo,hi = space.samples.index.min(),space.samples.index.max()
    guard = round(.20/space.d)
    if np.floor(lo)<guard or np.ceil(hi)>=len(axis)-guard:
        raise ValueError("Moved samples extend outside the saved filter support")
    return space


def check_transform():
    # Trilinear interpolation is exact for this field. The whole physical
    # configuration moves, including the vector components and its origin.
    axis = (np.arange(64)+.5)*.025-.8
    xyz = np.stack(np.broadcast_arrays(*np.ix_(axis,axis,axis)))
    rotation = basis("body")
    displacement = np.array([.003,-.004,.005])
    x,y,z = np.einsum("ji,j...->i...",rotation,xyz-displacement[:,None,None,None])
    density = Hill().bg + 1.e21*np.exp(-((x*x+y*y)/.07+z*z/.02))
    center,rot,tilt,gap = follow_axis(axis,density,rotation)
    if np.linalg.norm(center-displacement)>.002 or tilt>.02 or gap<=0:
        raise ArithmeticError("Failed density direction test")
    tensor = np.array([[1.,.1,-.7],[.7,-1.,.4],[.3,.2,0.]])
    constant = np.array([.2,.3,.9])[:,None,None,None]
    lab = np.einsum("ij,j...->i...",tensor,xyz)+constant
    local = np.einsum("ij,j...->i...",tensor,np.stack([x,y,z]))+constant
    moved = np.einsum("ij,j...->i...",rotation,local)
    sample = following_frame(axis,displacement,rotation)
    np.testing.assert_allclose(sample.magnetic(moved),FieldSpace(axis).magnetic(lab),
                               rtol=0,atol=2.e-13)


def inspect(t):
    data = load(t)
    reference = basis(getattr(t,"orientation","z"))
    axis,initial_data = cube(t,0)
    fixed = FieldSpace(axis,rotation=reference)
    start = fixed.magnetic(smooth(initial_data[:3],fixed.d,50))
    norm = fixed.samples.integral(start)
    np.testing.assert_allclose(norm,data.normB,rtol=1.e-11,atol=0.)
    results = []
    for ns in KEY_NS:
        j = ns//20
        _,raw = cube(t,ns)
        center,rotation,tilt,gap = follow_axis(axis,raw[3]/Q,reference)
        if "tilt_deg" in data.table[j]:
            np.testing.assert_allclose(tilt,float(data.table[j]["tilt_deg"]),atol=1.e-9,rtol=1.e-9)
        if ns==0:
            if tilt>1.e-10 or np.linalg.norm(center)>1.e-13:
                raise ArithmeticError("Off-center initial state")
            continue
        filtered = smooth(raw[:3],fixed.d,50)
        follow = following_frame(axis,center,rotation)
        c4,amp,_ = follow.transform(follow.magnetic(filtered)-start,norm)
        c0,orig,_ = fixed.transform(fixed.magnetic(filtered)-start,norm)
        np.testing.assert_allclose(orig[4],float(data.table[j]["B4_pct"]),atol=1.e-10,rtol=0.)
        nonaxis = np.dot(orig[1:],orig[1:])
        results.append(dict(case=t.name,time_ns=ns,tilt_deg=tilt,axis_gap_m2=gap,
                centroid_offset_mm=1000*np.linalg.norm(center),
                B3_fixed_pct=orig[3],B3_moving_pct=amp[3],
                B4_fixed_pct=orig[4],B4_moving_pct=amp[4],
                B4_relative_change_pct=100*(amp[4]/orig[4]-1),
                B3_share_nonaxis_pct=100*orig[3]**2/nonaxis,
                B4_share_nonaxis_pct=100*orig[4]**2/nonaxis,
                **overlap(c0,c4,fixed.weights)))
    return results


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("names",nargs="*")
    args = parser.parse_args()
    check_transform()
    table = []
    for trial in plan().values():
        if trial.factor=="controlled_n4" or (args.names and trial.name not in args.names):
            continue
        if not (OUT/trial.name/"modes.npz").is_file():
            continue
        result = inspect(trial)
        table.extend(result)
        print(trial.name,"max B4 percent change from moving axis",
            round(max(abs(d["B4_relative_change_pct"]) for d in result),5),flush=True)
    if not args.names:
        write_csv(OUT/"moving_axis.csv",table)

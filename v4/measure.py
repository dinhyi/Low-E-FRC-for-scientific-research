"""Read-only comparison of normalized spatial harmonics and phase in physical coordinates."""
import argparse
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from cases4 import OUT
from extensions import plan, rotation as trial_rotation
from data import cube, directory, read, write_csv
from azimuth import CylindricalSamples, verify_projection
from diagnose import shape, geometry
from hill import Hill, Q
from equilibrium import Smooth

SAMPLE = 64


def squared(a, weights):
    return np.sum(np.abs(a)**2 * weights)


def smooth(data, dx, sigma_mm):
    # Treat components separately. All sample points are more than 4 sigma
    # plus interpolation support from the boundary of the retained cube.
    return gaussian_filter(data, sigma=(0,)+(sigma_mm*.001/dx,)*3, mode="nearest")


class FieldSpace:
    def __init__(self, axis, resolution=SAMPLE, rotation=None):
        self.axis = axis
        self.d = axis[1]-axis[0]
        self.samples = CylindricalSamples(axis,resolution)
        self.weights = self.samples.weights[...,0]
        self.rotation = rotation
        if rotation is not None:
            points = self.samples.index*self.d+axis[0]
            physical = np.einsum("ij,j...->i...",rotation,points)
            self.samples.index = (physical-axis[0])/self.d
        idx = self.samples.index
        guard = round(.2/self.d)
        if int(np.floor(idx.min()))<guard or int(np.ceil(idx.max()))>=len(axis)-guard:
            raise ValueError("Insufficient filter guard")
        x,y,z = np.ix_(axis,axis,axis)
        radius2 = x*x+y*y+z*z
        self.sphere = radius2 < .4**2
        if rotation is not None:
            x,y,z = np.einsum("ji,j...->i...",rotation,np.stack(np.broadcast_arrays(x,y,z)))
        rr = x*x+y*y
        # Independent direct projection on the original grid. A broad annular
        # bell near the outer plasma at the equator avoids sharp radial cuts.
        envelope = np.exp(-0.5*((rr-.34**2)/(.07*.34))**2 - 0.5*(z/.052)**2)
        self.bell = (x-1j*y)**4*envelope
        self.bell *= 2/np.sum(rr**2*envelope)

    def magnetic(self, b):
        if self.rotation is not None:
            b = np.einsum("ji,j...->i...",self.rotation,b)
        return self.samples.project(b)

    def scalar(self, field):
        return map_coordinates(field,self.samples.index,order=1,mode="constant",cval=np.nan)

    def transform(self, delta, norm0):
        coeff = np.fft.rfft(delta,axis=-1,norm="forward")
        power = np.sum(np.abs(coeff)**2*self.samples.weights,axis=(0,1,2))
        power[1:-1] *= 2
        total = self.samples.integral(delta)
        if not np.isclose(power.sum(),total,rtol=1.e-11,atol=1.e-28):
            raise ArithmeticError("Parseval check")
        ampl = 100*np.sqrt(power/norm0)
        return coeff[...,4], ampl, 100*np.sqrt(total/norm0)

    def symmetry(self, c4):
        total = squared(c4,self.weights)
        if total == 0:
            return dict(mirror_pct=None,midplane_pct=None,rms_radius_m=None,rms_z_m=None)
        mirror = np.stack([c4[0].real,c4[1].imag,c4[2].real])
        parity = np.array([-1,-1,1])[:,None,None]
        symmetric = .5*(c4+c4[:,::-1]*parity)
        nz,nr = self.weights.shape
        z = ((np.arange(nz)+.5)*2/nz-1)[:,None]*.4
        r = np.sqrt(.4**2-z*z)*(np.arange(nr)+.5)[None,:]/nr
        return dict(mirror_pct=100*squared(mirror,self.weights)/total,
                    midplane_pct=100*squared(symmetric,self.weights)/total,
                    rms_radius_m=np.sqrt(squared(c4*r,self.weights)/total),
                    rms_z_m=np.sqrt(squared(c4*z,self.weights)/total))


def angle_and_size(value):
    # For delta B = Re[A exp(4i phi)], the direction of a maximum is -arg(A)/4.
    return (float(abs(value)),float((-np.angle(value,deg=True)/4)%90) if abs(value)>1.e-14 else None)


def analyze(trial, rotation=None):
    if rotation is None:
        rotation = trial_rotation(trial)
    folder = directory(trial)
    if read(folder/"complete.json").get("name")!=trial.name:
        raise ValueError("Unverified run")
    model = Smooth() if trial.profile=="smooth" else Hill()
    rows = []
    profiles = []
    maps, density_maps = [], []
    for ns in range(0,trial.duration_ns+1,trial.sample_ns):
        axis,data = cube(trial,ns)
        if ns==0:
            space = FieldSpace(axis,rotation=rotation)
            ix = space.sphere
            initial = data
            rawB = np.linalg.norm(initial[:3,ix])
            rawN = np.linalg.norm(initial[3,ix])
            ref = smooth(initial,space.d,50)
            refB = space.magnetic(ref[:3])
            refN = space.scalar(ref[3])
            normB = space.samples.integral(refB)
            normN = space.samples.integral(refN[None,...])
            cartB = np.linalg.norm(ref[:3,ix])
            init4 = np.fft.rfft(refB,axis=-1,norm="forward")[...,4]
            init_amp = 100*np.sqrt(2*squared(init4,space.weights)/normB)
            normal = np.array([0.,0.,1.]) if rotation is None else rotation[:,2]
            direct0 = sum(a*np.sum(space.bell*v) for a,v in zip(normal,initial[:3]) if a!=0)
        filtered = smooth(data,space.d,50) if ns else ref
        b = space.magnetic(filtered[:3])
        deltaB = b-refB
        deltaN = space.scalar(filtered[3])-refN
        c4, ampB, totalB = space.transform(deltaB,normB)
        d4, ampN, totalN = space.transform(deltaN[None,...],normN)
        stateB = c4+init4
        maps.append(c4)
        density_maps.append(d4[0])
        diff = data-initial
        # Axial component relative to the equilibrium's direction, on the raw mesh.
        direct = sum(a*np.sum(space.bell*v) for a,v in zip(normal,diff[:3]) if a!=0)
        amplitude,direction = angle_and_size(direct)
        row = dict(case=trial.name,time_ns=ns,
                   init4_pct=init_amp,B4_absolute_pct=100*np.sqrt(2*squared(stateB,space.weights)/normB),
                   B_raw_pct=100*np.linalg.norm(diff[:3,ix])/rawB,
                   N_raw_pct=100*np.linalg.norm(diff[3,ix])/rawN,
                   B_cart50_pct=100*np.linalg.norm(filtered[:3,ix]-ref[:3,ix])/cartB,
                   B50_pct=totalB,N50_pct=totalN,**space.symmetry(c4),
                   B4_share_pct=100*(ampB[4]/totalB)**2 if totalB>0. else None,
                   ring4_mT=1.e3*amplitude,ring4_deg=direction,ring4_real_mT=1.e3*direct.real,
                   ring4_imag_mT=1.e3*direct.imag,initial_ring4_mT=1.e3*abs(direct0))
        for k in range(13):
            row[f"B{k}_pct"] = ampB[k]
            row[f"N{k}_pct"] = ampN[k]
        if rotation is None:
            g = geometry(data[2],axis,model.radius)
            sh = shape(data[3]/Q,[axis]*3,model)
            if ns==0:
                flux0 = g["midplane_reversed_flux_mWb"]
            row.update(tilt_deg=sh["density_tilt_deg"],ellipse_pct=100*sh["n2_abs"],
                       odd1_pct=100*sh["odd_n1_abs"],flux_mWb=g["midplane_reversed_flux_mWb"],
                       flux_change_pct=100*(g["midplane_reversed_flux_mWb"]/flux0-1),
                       elongation=g["apparent_elongation"])
        if not all(v is None or np.isfinite(v) for k,v in row.items() if k!="case"):
            raise ArithmeticError(row)
        if ns in (120,400,800,1200,1600):
            for sigma in (25,50):
                fine = FieldSpace(axis,96,rotation)
                start = fine.magnetic(smooth(initial[:3],space.d,sigma))
                end = fine.magnetic(smooth(data[:3],space.d,sigma))
                four,amplitudes,total = fine.transform(end-start,fine.samples.integral(start))
                profiles.append(dict(case=trial.name,time_ns=ns,sigma_mm=sigma,B4_pct=amplitudes[4],
                      B4_share_pct=100*(amplitudes[4]/total)**2,B_total_pct=total,
                      **fine.symmetry(four)))
        rows.append(row)
    if len(rows)!=81:
        raise ValueError(trial)
    path = OUT/trial.name
    path.mkdir(exist_ok=True,parents=True)
    write_csv(path/"history.csv",rows)
    write_csv(path/"checks.csv",profiles)
    np.savez_compressed(path/"modes.npz",delta_B4_T=np.array(maps,dtype=np.complex64),
                       delta_rho4_C_m3=np.array(density_maps,dtype=np.complex64),
                       init_B4_T=init4,weights=space.weights,norm_B0_T2m3=normB,norm_rho0=normN,
                       t_ns=[r["time_ns"] for r in rows])
    print(trial.name, "B4, N4 (%), ring (mT,deg)", *(round(rows[-1][k],5) for k in
          ("B4_pct","N4_pct","ring4_mT","ring4_deg","midplane_pct")),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("names",nargs="+")
    args = parser.parse_args()
    verify_projection()
    for name in args.names:
        analyze(plan()[name])

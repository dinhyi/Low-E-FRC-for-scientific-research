"""Azimuthal components of changes to the large-scale vector field in R < 0.4 m."""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates

from compare import MODELS, OUT
from equilibrium import HERE
from plotfile import read_plot
from reduce_run import write_csv


class CylindricalSamples:
    """Midpoint quadrature in z, r and phi, including the cylindrical Jacobian."""
    def __init__(self, axis, nz):
        nr = nz // 2
        self.nphi = 2 * nz
        radius = 0.4
        z = (2*(np.arange(nz)+0.5)/nz-1)[:, None, None] * radius
        dr = np.sqrt(radius**2 - z**2) / nr
        r = dr * (np.arange(nr)+0.5)[None, :, None]
        phi = np.arange(self.nphi) * (2*np.pi/self.nphi)
        self.cos = np.cos(phi)
        self.sin = np.sin(phi)
        xyz = np.array(np.broadcast_arrays(r*self.cos, r*self.sin, z))
        self.index = (xyz - axis[0]) / (axis[1]-axis[0])
        self.weights = r * dr * (2*radius/nz) * (2*np.pi)
        if not np.isclose(self.weights.sum(), 4*np.pi*radius**3/3, rtol=0.001):
            raise ArithmeticError("Incorrect integration volume")

    def project(self, magnetic):
        x, y, z = [map_coordinates(v, self.index, order=1, mode="constant",
                                    cval=np.nan) for v in magnetic]
        return np.stack([x*self.cos + y*self.sin, y*self.cos - x*self.sin, z])

    def integral(self, field):
        return np.sum(np.mean(np.sum(field**2, axis=0), axis=-1, keepdims=True)*self.weights)

    def decompose(self, baseline, current):
        delta = current - baseline
        spectrum = np.fft.rfft(delta, axis=-1, norm="forward")
        power = np.sum(np.abs(spectrum)**2 * self.weights, axis=(0,1,2))
        power[1:-1] *= 2
        total = self.integral(delta)
        if not np.isclose(power.sum(), total, rtol=1e-11, atol=0.) or total <= 0:
            raise ArithmeticError("Azimuthal decomposition disagrees with vector integral")
        fractions = 100 * power / total
        # With mirror symmetry about the x and y axes, Br and Bz vary as
        # cos(4 phi), and Bphi as sin(4 phi). Sum their squared projections.
        fourth = spectrum[..., 4]
        aligned = fourth[0].real**2 + fourth[1].imag**2 + fourth[2].real**2
        mirror_pct = 200*np.sum(aligned*self.weights[..., 0])/power[4] if power[4] > 0 else 0.
        return dict(total_rms_pct=100*np.sqrt(total/self.integral(baseline)),
                    **{f"n{i}_share_pct":value for i, value in enumerate(fractions[:13])},
                    above12_share_pct=sum(fractions[13:]), n4_mirror_share_pct=mirror_pct)


def verify_projection():
    # A radial vector must project to n = 0. A fourth-order polynomial in
    # Cartesian coordinates tests the vector order, phase and interpolation.
    axis = (np.arange(96)+0.5)/60-0.8
    x, y, z = np.ix_(axis, axis, axis)
    samples = CylindricalSamples(axis, 96)
    field = samples.project(np.broadcast_arrays(x, y, 0*z+1))
    if np.max(np.abs(field[1])) > 1.e-12:
        raise ArithmeticError("Cartesian to cylindrical conversion failed")
    wave = ((x+1j*y)/0.4)**4
    for pattern, aligned in [(wave.real, 100.), (wave.imag, 0.)]:
        delta = samples.project(np.broadcast_arrays(x*0, y*0, pattern + z*0))
        test = samples.decompose(field, field+delta)
        if test["n4_share_pct"] < 99.99 or abs(test["n4_mirror_share_pct"]-aligned)>0.01:
            raise ArithmeticError(test)


def calculate():
    verify_projection()
    rows = []
    circles = []
    for case in MODELS:
        initial = {}
        for step in (0, 120, 400, 800, 1200, 1600):
            path = HERE/"runs"/case/"fields"/f"step{step:06d}"
            i, t, axes, data = read_plot(path, ["Bx", "By", "Bz"])
            if i != step or abs(t-step*1e-9)>1e-16:
                raise ValueError("Unexpected snapshot")
            dx = axes[0][1]-axes[0][0]
            for width_mm in ([50, 25, 0] if step in (0, 1600) else [50]):
                b = [gaussian_filter(data[k], width_mm*0.001/dx, mode="wrap")
                     for k in ("Bx", "By", "Bz")]
                if width_mm == 50 and step in (0, 1600):
                    phi = np.linspace(0., 2*np.pi, 361)
                    points = 0.34*np.stack([np.cos(phi), np.sin(phi), 0*phi])
                    bz = map_coordinates(b[2], (points-axes[0][0])/dx, order=1)
                    if step == 0:
                        reference = bz
                    else:
                        change = 1000*(bz-reference)
                        for angle, value in enumerate(change):
                            circles.append(dict(case=case, phi_deg=angle, delta_Bz_mT=value))
                for nz in (48, 96):
                    samples = CylindricalSamples(axes[0], nz)
                    field = samples.project(b)
                    if step == 0:
                        initial[width_mm,nz] = field
                    else:
                        rows.append(dict(case=case, time_ns=step, nz=nz, nr=nz//2,
                                         nphi=samples.nphi, sigma_mm=width_mm,
                                         **samples.decompose(initial[width_mm,nz], field)))
    write_csv(OUT/"azimuth.csv", rows)
    write_csv(OUT/"circle.csv", circles)


if __name__ == "__main__":
    calculate()

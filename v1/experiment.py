"""Paired-particle 3-D WarpX experiments. Each case must be started with this driver."""
import argparse
from dataclasses import dataclass, asdict
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

from hill import Hill, Q, MP, MU
from prepare import deck
from diagnose import diagnose
from trace import analyze

ROOT = Path(__file__).resolve().parent
RUNS = ROOT / "study" / "runs"


@dataclass(frozen=True)
class Case:
    name: str
    cells: int = 48
    pairs: int = 1            # 8 subpositions/cell, 2 particles per pair
    seed: int = 17
    duration_ns: int = 120
    sample_ns: int = 20
    dt_ns: float = 1.
    sub: int = 4
    loading: str = "paired"
    balance: str = "hill"
    mode: int = 0
    amplitude: float = 0.     # tilt in degrees or dimensionless density quadrupole
    azimuth_deg: float = 0.

    def setup(self, folder):
        m = Hill()
        steps, every = round(self.duration_ns/self.dt_ns), round(self.sample_ns/self.dt_ns)
        if (self.name!=Path(self.name).name or self.pairs<1 or min(steps,every)<1 or
                self.sub<2 or self.sub%2 or steps%every or
                not np.isclose(steps*self.dt_ns,self.duration_ns) or
                not np.isclose(every*self.dt_ns,self.sample_ns)):
            raise ValueError(self)
        if self.loading not in ("paired","random") or self.mode not in (0,1,2):
            raise ValueError(self)
        if not self.mode and self.amplitude:
            raise ValueError("No perturbation for mode 0")
        if abs(self.amplitude)>(4 if self.mode==1 else .1):
            raise ValueError("Only small perturbations are supported")
        dx, dt = 2*m.half_box/self.cells, self.dt_ns*1.e-9
        hall = dt*1.65*m.bc*3/(MU*Q*.5*m.bg*dx**2*self.sub)
        if hall>.25 or dt*Q*1.65*m.bc/MP>.15 or dt*6*np.sqrt(m.ti*Q/MP)>.25*dx:
            raise ValueError("Time-step estimate too large")
        text = deck(m,self.cells,2,steps,every,self.seed,dt,self.sub)
        # A single grid avoids transfers between subdomains on the local GPU.
        text = text.replace("amr.max_grid_size = 32",f"amr.max_grid_size = {self.cells}")
        head, tail = text.split("proton.injection_style",1)
        text = head+"proton.injection_style = none\n\nwarpx.reduced_diags_names"+tail.split("warpx.reduced_diags_names",1)[1]
        text = text.split("warpx.B_ext_grid_init_style")[0]+"warpx.sort_intervals = -1\nparticles.species_names"+text.split("particles.species_names")[1]
        # Request allocation of external current on all three directions;
        # all values, including guards, are replaced in beforeInitEsolve.
        text += "".join(f'hybrid_pic_model.J{v}_external_grid_function(x,y,z,t) = "1.e-80"\n' for v in "xyz")
        text = "# Requires experiment.py to load fields and protons before the initial diagnostics.\n"+text
        text += "\namrex.the_arena_init_size = 536870912\namrex.abort_on_out_of_gpu_memory = 1\n"
        # Avoid a separate momentum synchronization / push at every step.
        text=text.replace("energy.intervals = 1\n",f"energy.intervals = {every}\n")
        if self.duration_ns>120:
            for diag in ("extrema","count"):
                text=text.replace(f"{diag}.intervals = 1\n",f"{diag}.intervals = {every}\n")
        # Only the 3-D snapshots need full diagnostics. Keep per-step extrema and totals.
        ppc = self.pairs*16
        b = text.encode("ascii")
        params = dict(case=asdict(self), model=m.report(), cells=self.cells, dx_m=dx, ppc=ppc,
                      seed=self.seed, method="curl",steps=steps,every=every,dt_s=dt,substeps=self.sub,
                      hall_estimate=hall, particles=ppc*self.cells**3,
                      fields_bytes_estimate=self.cells**3*9*8*(1+steps//every),
                      inputs_sha256=hashlib.sha256(b).hexdigest())
        if shutil.disk_usage(ROOT).free<params["fields_bytes_estimate"]*1.3+1_000_000_000:
            raise OSError("Insufficient free space")
        folder.mkdir(parents=True,exist_ok=False)
        (folder/"inputs").write_bytes(b)
        write_json(folder/"parameters.json",params)


def write_json(path, data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n", encoding="utf-8")


def density_seed(m,c,x,y,z):
    if not c.mode:
        return 0.
    r2 = x*x+y*y
    scale = 4*(m.peak-m.bg)*np.maximum(0,1-(r2+z*z)/m.radius**2)/m.radius**2
    b = np.radians(c.azimuth_deg)
    u = x*np.cos(b)+y*np.sin(b)
    v = -x*np.sin(b)+y*np.cos(b)
    if c.mode==1:
        a = np.radians(c.amplitude)
        return scale*((u*np.cos(a)-z*np.sin(a))**2-u*u)
    return scale*r2*c.amplitude*(u*u-v*v)/m.radius**2


def make_density(c):
    from balance_scan import corrected_density
    m=Hill()
    v=(np.arange(2*c.cells)+.5)*m.half_box/c.cells-m.half_box
    x,y,z=np.ix_(v,v,v)
    if c.balance=="poisson":
        dens=corrected_density(m,c.cells)
    elif c.balance=="hill":
        dens=m.density(np.hypot(x,y),z)
    else:
        raise ValueError(c.balance)
    return dens+density_seed(m,c,x,y,z)


def add_protons(pc, c, density):
    """Generate deterministic velocity pairs at identical positions, SI proper velocities."""
    m = Hill()
    n = c.cells
    dx = 2*m.half_box/n
    half_grid = -m.half_box+(np.arange(2*n)+.5)*(dx/2)
    sigma = np.sqrt(m.ti*Q/MP)
    rng = np.random.default_rng(c.seed)
    sums = np.zeros(6)
    nper = c.pairs*2
    chunk = max(1,1_800_000//(nper*(2*n)**2))
    for i in range(0,2*n,chunk):
        xyz = np.meshgrid(half_grid[i:i+chunk],half_grid,half_grid,indexing="ij")
        x,y,z=[arr.ravel() for arr in xyz]
        dens = density[i:i+chunk].ravel()
        if np.min(dens)<m.bg*.6:
            raise ValueError("Particle weights too small")
        w = np.repeat(dens*(dx/2)**3/nper,nper)
        u = []
        for k in range(3):
            if c.loading=="paired":
                base = sigma*rng.standard_normal(len(x)*c.pairs)
                vel = np.empty(len(w))
                vel[0::2],vel[1::2]=base,-base
            else:
                vel = sigma*rng.standard_normal(len(w))
            u.append(vel)
            sums[1+k] += np.sum(w*vel)
            sums[4] += np.sum(w*vel**2)
        sums[0] += w.sum()
        sums[5] += w.size
        pc.add_particles(x=np.repeat(x,nper),y=np.repeat(y,nper),z=np.repeat(z,nper),
                         ux=u[0],uy=u[1],uz=u[2],w=w)
    write_json(Path("loading.json"),dict(weight=sums[0],bulk_proper_ms=(sums[1:4]/sums[0]).tolist(),
               kinetic_eV=sums[4]*MP/(3*Q*sums[0]),particles=int(sums[5])))


def worker():
    from pywarpx import callbacks, geometry, libwarpx, warpx
    cfg = json.loads(Path("parameters.json").read_text())
    c = Case(**cfg["case"])
    if hashlib.sha256(Path("inputs").read_bytes()).hexdigest()!=cfg["inputs_sha256"]:
        raise ValueError("Input hash mismatch")
    geometry.dims=3
    if libwarpx.libwarpx_so.Config.have_gpu:
        raise RuntimeError("Unvalidated accelerator build. Use the validated warpx-env CPU backend.")
    def inject():
        from lattice import lattice,install
        density=make_density(c)
        install(warpx,libwarpx,lattice(Hill(),c,density))
        add_protons(warpx.particles.get("proton"),c,density)
    callbacks.installbeforeInitEsolve(inject)
    print(libwarpx.libwarpx_so.Config,flush=True)
    libwarpx.initialize([sys.executable,"inputs"])
    extrema=np.loadtxt("diags/reducedfiles/extrema.txt",ndmin=2)
    if not (.70<extrema[0,-1]<1.05 and 1.e4<extrema[0,5]<2.e5):
        raise RuntimeError("Missing startup fields")
    warpx.step(-1)
    libwarpx.finalize()


def run(c):
    folder=RUNS/c.name
    c.setup(folder)
    print("start",c,flush=True)
    start=time.monotonic()
    with (folder/"warpx.log").open("xb") as log:
        proc=subprocess.run([sys.executable,"-u",str(Path(__file__).resolve()),"--worker"],
                            cwd=folder, stdout=log,stderr=subprocess.STDOUT)
    text=(folder/"warpx.log").read_text(errors="replace")
    cfg=json.loads((folder/"parameters.json").read_text())
    write_json(folder/"execution.json",dict(seconds=time.monotonic()-start,threads=os.getenv("OMP_NUM_THREADS"),
         python=sys.executable,returncode=proc.returncode))
    if (proc.returncode or f"STEP {cfg['steps']} ends." not in text
            or "Unused ParmParse Variables:" in text or "amrex::Abort" in text):
        raise RuntimeError(f"Inspect {folder/'warpx.log'}")
    init=json.loads((folder/"loading.json").read_text())
    counts=np.loadtxt(folder/"diags/reducedfiles/count.txt")
    peak=np.loadtxt(folder/"diags/reducedfiles/extrema.txt")
    if (not np.isfinite(peak).all() or np.max(peak[:,5])>1.e6 or
            np.max(peak[:,-1])>1.65*Hill().bc or np.ptp(peak[:,-1])<1e-8):
        raise RuntimeError("Field excursion or frozen fields: reject case")
    if not (np.all(counts[:,2]==cfg["particles"]) and
            np.allclose(counts[:,4],init["weight"],rtol=2e-10)):
        raise ValueError("Injection/weight mismatch")
    diagnose(folder)
    analyze(folder)


if __name__=="__main__":
    if sys.argv[1:]==["--worker"]:
        worker()
    else:
        parser=argparse.ArgumentParser(description=__doc__)
        parser.add_argument("name")
        for k,v in asdict(Case("")).items():
            if k!="name":
                parser.add_argument("--"+k,type=type(v),default=v)
        run(Case(**vars(parser.parse_args())))


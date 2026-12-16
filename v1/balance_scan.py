"""Static Hill equilibrium, Yee/linear-CIC reconstruction without a time advance.

Reconstruct the spatial operators on the default unperturbed deck, setting
the *mean* ion current to zero and using a scalar ion pressure. This is not
the force on each particle. See study/balance/README.md for the definitions.
"""
from argparse import ArgumentParser
from pathlib import Path
import csv
import json
import numpy as np

from hill import Hill, MU, Q
from plotfile import read_plot

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "study" / "balance"
HALO = 3


def cic_density(model, nodes, dx, side):
    """Exact CIC sum for NUniformPerCell positions on the quartic Hill profile.

    Inside the sphere the separable stencil is evaluated by its moments.
    Only nodes whose stencil straddles the sphere need all (2*side)^3 points.
    """
    x, y, z = nodes
    a = model.radius
    fractions = (np.arange(-side, side) + 0.5) / side
    weight = (1 - abs(fractions)) / side
    offsets = fractions * dx
    variance = weight @ (offsets**2)
    fourth = weight @ (offsets**4)
    r2 = x*x+y*y
    mean_r2 = r2 + 2*variance
    mean_r4 = r2**2 + 8*variance*r2 + 2*(fourth + variance**2)
    avg = mean_r2 - (mean_r4 + mean_r2*(z*z + variance)) / a**2
    radius = np.sqrt(r2 + z*z)
    extent = np.sqrt(3.) * offsets[-1]
    avg[radius > a+extent] = 0.
    seam = abs(radius-a) <= extent
    xs, ys, zs = [p[seam] for p in np.broadcast_arrays(*nodes)]
    near = np.zeros_like(xs)
    # Cache x^2, y^2 and z^2 once per offset.
    squares = [[(v+o)**2 for o in offsets] for v in (xs, ys, zs)]
    for i, X in enumerate(squares[0]):
        for j, Y in enumerate(squares[1]):
            radius2 = X+Y
            depth = a*a-radius2
            subtotal = np.zeros_like(xs)
            for k, Z in enumerate(squares[2]):
                subtotal += weight[k] * np.maximum(0., depth-Z)
            near += weight[i]*weight[j]*radius2*subtotal / a**2
    avg[seam] = near
    return model.bg + 4*(model.peak-model.bg)*avg/a**2


def average(arr, axis, side):
    return (arr + np.roll(arr, -side, axis=axis))*0.5


def curl(fields, dx, side):
    def derivative(arr, axis):
        return (np.roll(arr, -side, axis=axis)-arr)/(side*dx)
    return [derivative(fields[k], j)-derivative(fields[j], k) for j,k in ((1,2),(2,0),(0,1))]


def magnetic_force(model, nodes, dx):
    """Reconstruct the curl prescription for J_ext of prepare.external_current."""
    half = dx*0.5
    x,y,z = nodes
    A = [-y*model.potential_factor(np.hypot(x+half,y), z),
         x*model.potential_factor(np.hypot(x,y+half), z), np.zeros(np.broadcast(x,y,z).shape)]
    B = curl(A, dx, 1)
    del A
    # B - mu0 H is B inside cut and the curl-free face gradient outside.
    # Compute its curl directly instead of cancelling two large currents.
    center = [v+half for v in nodes]
    distance = np.sqrt(sum(v*v for v in center))
    potential = model.bc*center[2]*(2 + (model.radius/np.maximum(model.radius,distance))**3)/3
    cut = 0.5*(model.radius+model.screen_start)
    plasma_field = []
    for i in range(3):
        r2 = sum(v*v for v in (nodes[i],center[(i+1)%3],center[(i+2)%3]))
        gradient = (potential-np.roll(potential,1,axis=i))/dx
        plasma_field.append(np.where(r2 > cut**2,gradient,B[i]))
    J = curl(plasma_field, dx, -1)
    del plasma_field, potential
    # HybridPICSolveECartesian: average each current and B component to
    # nodes first, then form the cross product, then interpolate to the edge.
    for i in range(3):
        J[i] = average(J[i],i,-1)/MU
    nodal = [average(average(B[i],(i+1)%3,-1),(i+2)%3,-1) for i in range(3)]
    force = [average(J[j]*nodal[k]-J[k]*nodal[j], i, 1)
             for i,(j,k) in enumerate(((1,2),(2,0),(0,1)))]
    return B, force


def verify_initial_output(model, folder):
    """Cell-center the reconstructed lattice and compare all initial cells."""
    corrected = folder.startswith("correct")
    path = (ROOT/"study" if corrected else ROOT)/"runs"/folder
    config = json.loads((path/"parameters.json").read_text())
    n, dx = config["cells"], config["dx_m"]
    step,t,xyz,fields = read_plot(path/"fields/step000000","rho Bx By Bz Ex Ey Ez".split())
    expected = (np.arange(n)+0.5)*dx-model.half_box
    if step!=0 or t!=0 or any(not np.allclose(axis,expected) for axis in xyz):
        raise ValueError(f"Not the requested frame for {folder}")
    # Extend past the physical box; discard halos after converting to cell centers.
    padded = np.arange(-n//2-HALO,n//2+HALO)*dx
    nodes = np.ix_(padded,padded,padded)
    crop = (slice(HALO,-HALO),)*3
    B, force = magnetic_force(model,nodes,dx)
    if corrected:
        case = config["case"]
        if case["balance"]!="poisson" or case["mode"] or case["loading"]!="paired":
            raise ValueError("Need the unperturbed paired Poisson equilibrium")
        # Alternative spectral route, without reconstructing subcell weights.
        # The Fourier symbol of a forward edge gradient is (exp(i*k*h)-1)/h.
        # Match the DC mode to the charge of the original Hill particles.
        sym = (np.exp(2j*np.pi*np.arange(n)/n)-1)/dx
        grad = np.ix_(sym,sym,sym)
        rhs = sum(s.conj()*np.fft.fftn(f[crop]) for s,f in zip(grad,force))
        divisor = sum(abs(s)**2 for s in grad)
        divisor[0,0,0] = 1.
        charge = np.fft.ifftn(rhs/divisor).real/(model.ti+model.te)
        charge += Q*cic_density(model,nodes,dx,2)[crop].mean()-charge.mean()
        E = [(f[crop]-model.te*(np.roll(charge,-1,i)-charge)/dx)/average(charge,i,1)
             for i,f in enumerate(force)]
    else:
        charge = Q*cic_density(model,nodes,dx,config["side"])[crop]
        analytic = model.density(np.hypot(nodes[0],nodes[1]),nodes[2])[crop]
        E = electric_edges(model,analytic)
    b_err, e_err = [], []
    for i, v in enumerate("xyz"):
        charge = average(charge,i,1)
        b = average(B[i],i,1)
        e = average(average(E[i],(i+1)%3,1),(i+2)%3,1)
        b_err.append(float(abs(b[crop]-fields["B"+v]).max()))
        e_err.append(float(abs(e-fields["E"+v]).max()))
    errors = dict(charge_C_m3=float(abs(charge-fields["rho"]).max()),
                  B_T=max(b_err), E_V_m=max(e_err))
    if (errors["charge_C_m3"]>1e-8 or errors["B_T"]>1e-9 or errors["E_V_m"]>1e-4):
        raise ValueError(f"Step 0 field check failed for {folder}: {errors}")
    return errors


def _full_grid(model, cells):
    """Yee node coordinates on a periodic box and force components at edges."""
    if cells < 40 or cells > 112 or cells % 8:
        raise ValueError("Use a multiple of 8 from 40 to 112 for the full correction.")
    d = 2*model.half_box/cells
    a = np.arange(-cells//2-HALO,cells//2+HALO)*d
    nodes = np.ix_(a,a,a)
    _, force = magnetic_force(model,nodes,d)
    crop = (slice(HALO,-HALO),)*3
    return d, tuple(v[crop] for v in np.broadcast_arrays(*nodes)), [v[crop].copy() for v in force]


def _deposit(particles, side):
    """Periodic CIC deposition on the full unique-node grid."""
    result = particles
    for i in range(3):
        rows = np.moveaxis(result,i,0)
        cells = len(rows)//side
        groups = rows.reshape(cells,side,*rows.shape[1:])
        f = ((np.arange(side)+0.5)/side)[None,:,None,None]
        result = np.moveaxis(((groups*(1-f)).mean(1) + np.roll((groups*f).mean(1),1,0)),0,i)
    return result


def electric_edges(model, nodal):
    """Return Ex, Ey, Ez on unique periodic edges, each shape (N,N,N).

    The index refers to the lower node of each directed edge. Extend with
    periodic copies where a field interface needs the duplicated high node.
    """
    if not np.isfinite(nodal).all() or nodal.min() <= 0:
        raise ValueError("Expected positive nodal density")
    dx = 2*model.half_box/len(nodal)
    return [model.ti*np.log(np.roll(nodal,-1,axis=i)/nodal)/dx for i in range(3)]


def _correction(delta, side):
    """D^T (D D^T)^-1 delta for separable periodic deposition D."""
    n = len(delta)
    f = (np.arange(side)+0.5)/side
    diag = np.sum((f*f+(1-f)**2))/side**2
    off = np.sum(f*(1-f))/side**2
    eigenvalue = diag+2*off*np.cos(2*np.pi*np.arange(n)/n)
    x,y,z = np.ix_(eigenvalue,eigenvalue,eigenvalue)
    result = np.fft.ifftn(np.fft.fftn(delta)/(x*y*z)).real
    for i in range(3):
        rows = np.moveaxis(result,i,0)
        plus = np.roll(rows,-1,axis=0)
        transposed = np.empty((n*side,*rows.shape[1:]))
        for g,frac in enumerate(f):
            transposed[g::side] = (rows*(1-frac) + plus*frac)/side
        result = np.moveaxis(transposed,0,i)
    return result


def corrected_density(model, cells, side=2, method="poisson"):
    """Positive ion density in m^-3 at uniform subcell positions, axis order x,y,z.

    The returned array has shape (cells*side,)*3, subcell centers at
    -half_box + (i+0.5)*dx/side. Divide the density between identical
    position replicas before converting to macro weights.
    """
    if side < 2 or cells*side > 224:
        raise ValueError("Need side>=2 and cells*side<=224 for the full inverse.")
    dx,nodes,force = _full_grid(model,cells)
    coords = (np.arange(cells*side)+0.5)*dx/side - model.half_box
    x,y,z = np.ix_(coords,coords,coords)
    initial = model.density(np.hypot(x,y),z)
    deposited = _deposit(initial,side)
    if method == "poisson":
        divergence = sum((f-np.roll(f,1,axis=i))/dx for i,f in enumerate(force))
        root = -4*np.sin(np.pi*np.arange(cells)/cells)**2 / dx**2
        X,Y,Z = np.ix_(root,root,root)
        spectrum = X+Y+Z
        spectrum[0,0,0] = 1.
        target = np.fft.ifftn(np.fft.fftn(divergence)/spectrum).real / (Q*(model.ti+model.te))
        # The DC mode is free. Keep the total weight of the original load.
        target += deposited.mean()-target.mean()
    elif method == "cic":
        x,y,z = nodes
        target = model.density(np.hypot(x,y),z)
    else:
        raise ValueError("method must be poisson or cic")
    result = initial+_correction(target-deposited,side)
    if not np.isfinite(result).all() or result.min()<0.5*model.bg:
        raise ValueError(f"Subcell density below safety limit: {result.min()/model.bg:.4g} x background")
    return result


def scan(model, n, side=2, width=.05, nodal=None):
    """Accumulate edge component norms on the positive octant by reflection."""
    if n<40 or n%8 or n>640 or side<1 or not 0<width<model.radius:
        raise ValueError("Need 40 to 640 cells in multiples of 8, side>=1 and 0<width<a.")
    dx = 2*model.half_box/n
    # Extra node at each physical end, with half weight. Periodic duplicates
    # are counted only once. x edges for example have no x endpoint.
    end = n//2
    t = np.arange(-HALO,end+1+HALO)
    slab = max(1,800_000//len(t)**2 - 2*HALO)
    norms = {}
    for start in range(0,end+1,slab):
        stop = min(start+slab,end+1)
        axes = [np.arange(start-HALO,stop+HALO),t,t]
        nodes = np.ix_(*[v*dx for v in axes])
        if nodal is None:
            density = cic_density(model,nodes,dx,side)
        else:
            if nodal.shape != (n,)*3:
                raise ValueError("Provide one periodic nodal density value per unique node.")
            density = nodal[np.ix_(*[(ax+end)%n for ax in axes])]
        raw = model.density(np.hypot(nodes[0],nodes[1]),nodes[2])
        _, force = magnetic_force(model,nodes,dx)
        for i in range(3):
            crop = tuple(slice(HALO,-HALO-int(k==i and (k!=0 or stop==end+1))) for k in range(3))
            indices = np.ix_(*[v[crop[k]] for k,v in enumerate(axes)])
            radius = np.sqrt(sum((u+0.5*(k==i))**2 for k,u in enumerate(indices)))*dx
            weight = 2.
            for k,u in enumerate(indices):
                if k!=i:
                    weight = weight*np.where((u==0)|(u==end),1.,2.)
            weight = np.broadcast_to(weight,radius.shape)
            charge = Q*average(density,i,1)[crop]
            dn = (np.roll(density,-1,axis=i)-density)[crop]/dx
            grad_p = Q*(model.ti+model.te)*dn
            residual = force[i][crop]-grad_p
            e_ohm = (force[i][crop]-Q*model.te*dn)/charge
            e_initial = model.ti*np.log(np.roll(raw,-1,axis=i)[crop]/raw[crop])/dx
            e_cic = model.ti*np.log(np.roll(density,-1,axis=i)[crop]/density[crop])/dx
            terms = [weight,weight*grad_p**2,weight*residual**2,
                     weight*e_ohm**2,weight*(e_ohm-e_initial)**2,weight*(e_ohm-e_cic)**2]
            s = radius-model.radius
            regions = dict(box=True, sphere=s<=0, inner_fixed=s < -width,
                           layer_fixed=abs(s)<=width, outer_fixed=s>width,
                           inner_2dx=s < -2*dx, layer_2dx=abs(s)<=2*dx)
            for name,mask in regions.items():
                total = norms.setdefault(name,np.zeros(len(terms)))
                total += [np.sum(v,where=mask) for v in terms]
    if norms["box"][0]!=3*n**3:
        raise ArithmeticError("Edge weights do not sum to the full box.")
    rows = []
    for name,(count,grad2,force2,e2,err2,alt2) in norms.items():
        rows.append(dict(cells=n,positions_per_cell=side**3,dx_mm=dx*1e3,region=name,components=int(count),
                         rel_force_local=np.sqrt(force2/grad2) if name!="outer_fixed" else None,
                         rel_force_global=np.sqrt(force2/norms["box"][1]),
                         share_force_squared=force2/norms["box"][2],
                         rel_initial_E_global=np.sqrt(err2/norms["box"][3]),
                         rel_cic_E_global=np.sqrt(alt2/norms["box"][3])))
    return rows


def audit_correction(model,n,side=2):
    """Check the actual *redeposited* corrected weights, not only the Poisson solution."""
    dx,nodes,F = _full_grid(model,n)
    baseline = cic_density(model,nodes,dx,side)
    coords = (np.arange(n*side)+0.5)*dx/side - model.half_box
    x,y,z = np.ix_(coords,coords,coords)
    raw = model.density(np.hypot(x,y),z)
    corrected = corrected_density(model,n,side)
    nodal = _deposit(corrected,side)
    gradient = [Q*(model.ti+model.te)*(np.roll(nodal,-1,i)-nodal)/dx for i in range(3)]
    residual = [f-g for f,g in zip(F,gradient)]
    # The least-squares residual must be divergence free.
    div = sum((v-np.roll(v,1,axis=i))/dx for i,v in enumerate(residual))
    poisson_error = np.max(abs(div))*dx/max(np.max(abs(v)) for v in F)
    # Independent check of the reconstructed force norm using every cell.
    full_residual = np.linalg.norm(residual)/np.linalg.norm(gradient)
    rows = scan(model,n,side,nodal=nodal)
    if not np.isclose(full_residual,rows[0]["rel_force_local"],rtol=0,atol=1.e-10):
        raise ArithmeticError("Full-box and octant force integrals disagree")
    if poisson_error>1e-9 or abs(nodal.mean()/baseline.mean()-1)>1e-13:
        raise ArithmeticError("Poisson or total density check failed")
    far = sum(v*v for v in nodes)>=0.55**2
    stats = dict(cells=n,positions_per_cell=side**3,min_subcell_over_bg=corrected.min()/model.bg,
                 max_subcell_over_peak=corrected.max()/model.peak,
                 min_node_over_bg=nodal.min()/model.bg, max_node_over_peak=nodal.max()/model.peak,
                 delta_mass_rel=corrected.mean()/raw.mean()-1,
                 subcell_delta_rms_rel=np.linalg.norm(corrected-raw)/np.linalg.norm(raw),
                 far_mean_node_over_bg=nodal[far].mean()/model.bg,
                 far_max_node_rel_delta=abs(nodal[far]/model.bg-1.).max(),
                 relative_div_residual=poisson_error,
                 rel_force_local_box=full_residual,
                 rel_force_global_ref_original_gradient=np.linalg.norm(residual) /
                 np.linalg.norm([Q*(model.ti+model.te)*(np.roll(baseline,-1,i)-baseline)/dx for i in range(3)]))
    return stats, rows


def save_csv(name, rows):
    with (OUT/name).open("w",newline="") as out:
        writer = csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cells",nargs="+",type=int,default=[40,48,64,80,96,128,160,192,256,320,384,512])
    parser.add_argument("--side",type=int,default=2)
    parser.add_argument("--corrected",nargs="+",type=int,default=[40,48,64,80,96])
    args = parser.parse_args()
    model = Hill()
    OUT.mkdir(parents=True,exist_ok=True)
    tags = []
    for tag in ("reference64","noise48"):
        if (ROOT/"runs"/tag/"fields"/"step000000"/"Header").is_file():
            tags.append(tag)
        else:
            print("No saved initial field available for",tag)
    for n in (40,48,64,80,96):
        path = ROOT/"study"/"runs"/f"correct{n}"
        if (path/"fields"/"step000000"/"Header").is_file() and (path/"execution.json").is_file():
            tags.append(path.name)
    results = dict(model=model.report(),fixed_halfwidth_m=.05,
                   step0_abs_error={tag:verify_initial_output(model,tag) for tag in tags})
    print(results["step0_abs_error"])
    original = []
    for n in args.cells:
        rows = scan(model,n,args.side,results["fixed_halfwidth_m"])
        original += rows
        print(f"Original: {n} cells, full-box error {rows[0]['rel_force_local']:.3%}")
    save_csv(f"scan_{args.side**3}ppc.csv",original)
    corrected = []
    summary = []
    for n in args.corrected:
        if n*args.side>224 or n>112:
            print(f"Skipping full inverse at {n} cells due to memory limit.")
            continue
        stats, rows = audit_correction(model,n,args.side)
        corrected += rows
        summary.append(stats)
        print(f"Poisson: {n} cells, full-box error {rows[0]['rel_force_local']:.3%}")
    if summary:
        save_csv(f"poisson_{args.side**3}ppc.csv",corrected)
        save_csv(f"weights_{args.side**3}ppc.csv",summary)
    (OUT/"checks.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    main()

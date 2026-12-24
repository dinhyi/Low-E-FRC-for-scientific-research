"""Local V7-SW validation. Run python -B -m v7.verify25 --all.

The primary spectrum covers all eight sectors and both walls and closures.
The four selected sectors also have same-mesh and refined tied/std modes.
Only the post-processing comparison sees both the IVP and FEM solutions.
"""
import os

# The package initializer does not import numpy. Set these before scipy/numpy.
for _key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_key] = "1"

import argparse
import csv
from dataclasses import fields
import hashlib
from io import BytesIO, StringIO
import json
import sys

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from . import baselines, ivp
from .campaign_types import EXP25, ModeData
from .legacy import module
from .linear import V7Equilibrium, _principal

BASELINE = "V7-SW"
RESULTS = EXP25 / "results"
SELECTED = ((4, "even"), (3, "even"), (1, "odd"), (2, "even"))
ALL_SECTORS = tuple((n, p) for n in range(1, 5) for p in ("even", "odd"))
MESHES = {16: (10, 16), 32: (21, 32), 56: (37, 56)}
MODE_LIMIT, TOTAL_LIMIT = 3_000_000, 10_000_000


def mode_name(n, parity, n_fem=32, wall_bc="tied", closure="std"):
    return f"modes/{n}{parity[0]}_{wall_bc}_{closure}_n{n_fem}.npz"


def save_mode(path, mode):
    """Write all frozen ModeData fields, including mass-normalized free DOFs."""
    np.savez_compressed(path, **{k.name: getattr(mode, k.name) for k in fields(ModeData)})


def load_mode(path):
    with np.load(path, allow_pickle=False) as data:
        return ModeData(**{k.name: data[k.name] if k.name == "x" else data[k.name].item()
                           for k in fields(ModeData)})


def _json(data):
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()


def _csv(rows):
    buf = StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def _pick(row, keys):
    return {k: row[k] for k in keys.split()}


def _intersections(eq, levels, z=.25):
    """Bracket each leg separately. Some high-u contours do not reach this z."""
    peak = minimize_scalar(lambda r: -eq.flux(r, z), bounds=(0, eq.rc),
                           method="bounded", options={"xatol": 1e-12})
    if not peak.success:
        raise ArithmeticError("Cannot locate the off-midplane flux maximum")
    roots = {}
    for level in levels:
        if level >= -peak.fun:
            roots[level] = None
            continue
        def difference(r):
            return eq.flux(r, z) - level
        roots[level] = np.array([brentq(difference, 0., peak.x),
                                 brentq(difference, peak.x, eq.rc)])
    return roots


def _leg_rows(mode, sample, geom, midplane, roots):
    for info, line in zip(midplane, geom[-1]):
        level, r, z = line[:3]
        X = r * sample(r, z)[3]
        peak = np.max(abs(X))
        odd = mode.parity == "odd"
        if odd and info["phase_deg"] is not None:
            raise ArithmeticError("Odd midplane phase must be undefined")
        yield dict(**info, z_m=0., X_in=X[128], X_out=X[0],
                   status="symmetry_node" if odd else "resolved" if info["resolved"] else "weak")
        for height in (-.25, .25):
            row = dict(info, z_m=height, r_in=None, r_out=None, X_in=None, X_out=None,
                       ratio=None, phase_deg=None, min_leg_vs_peak=None, resolved=0,
                       status="no_intersection")
            pair = roots[level]
            if pair is not None:
                a, b = pair * sample(pair, height)[3]
                weak = min(abs(a), abs(b)) / peak if peak else 0.
                row.update(r_in=pair[0], r_out=pair[1], X_in=a, X_out=b,
                           ratio=abs(a/b) if b else None, min_leg_vs_peak=weak,
                           phase_deg=np.angle(a*b, deg=True) if weak > 1e-12 else None,
                           resolved=int(weak >= .1), status="resolved" if weak >= .1 else "weak")
            yield row


def _structure_figure(modes):
    """Signed meridional sections, each component scaled by its own maximum."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=(11, 10), layout="constrained")
    axes = fig.subplots(len(modes), 7, sharex=True, sharey=True)
    labels = ("xi_r", "xi_phi / i", "xi_z", "b_r", "b_phi / i", "b_z", "X")
    for i, mode in enumerate(modes):
        r, z = np.meshgrid(np.linspace(0, mode.rc, 120), np.linspace(-mode.L, mode.L, 301))
        a, t, c, qr, qt, qz, br, bz = mode.eval(r, z)
        flux = mode.eq.flux(r, z)
        for j, v in enumerate((a, t, c, qr, qt, qz, r*(a*bz - c*br))):
            ax = axes[i, j]
            im = ax.pcolormesh(r, z, v/np.max(abs(v)), shading="auto", cmap="RdBu_r",
                               vmin=-1, vmax=1)
            ax.contour(r, z, flux, levels=[0.], colors="0.2", linewidths=.6)
            if not i:
                ax.set_title(labels[j])
            if not j:
                ax.set_ylabel(f"{mode.n}{mode.parity[0]}   z (m)")
            if i == len(modes)-1:
                ax.set_xlabel("r (m)")
    fig.suptitle("V7-SW    |    tied, std    |    21 x 32 Q2    |    black contour u = 0")
    fig.colorbar(im, ax=axes, shrink=.72, label="Signed component / peak magnitude")
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=140)
    return buf.getvalue()


def _jobs():
    for n_fem in MESHES:
        if n_fem == 32:
            for wall in ("tied", "slip"):
                for closure in ("std", "eff"):
                    yield n_fem, wall, closure, ALL_SECTORS
        else:
            yield n_fem, "tied", "std", SELECTED


def _mesh_rows(spectrum):
    for n, parity in SELECTED:
        rows = {r["n_fem"]: r for r in spectrum if (r["n"], r["parity"]) == (n, parity)
                and r["wall_bc"] == "tied" and r["closure"] == "std"}
        for size, row in rows.items():
            yield dict(_pick(row, "n parity wall_bc closure nr nz n_fem gamma_tau gamma_us"),
                       role={16: "same_mesh", 32: "reference", 56: "fine"}[size],
                       rel_to_reference=row["gamma_tau"]/rows[32]["gamma_tau"] - 1,
                       rel_to_fine=row["gamma_tau"]/rows[56]["gamma_tau"] - 1)


def _fem_gate(row):
    return bool(row["residual"] < 1e-7 and row["w_asym"] < 1e-12 and row["k_asym"] < 1e-12
                and row["direct_error"] < 1e-8 and row["curvature_rel"] < .02)


def build_fem(eq, sha):
    """Solve in memory, retaining no matrices in the published mode packages."""
    if not __debug__:
        raise RuntimeError("The archived energy checks require assertions enabled")
    fem, compare = module("fem"), module("compare")
    geom = compare.geometry(eq)
    roots = _intersections(eq, compare.LEVELS)
    files, plot_modes = {}, {}
    spectrum, energy, polarization, legs = [], [], [], []
    for size, wall, closure, sectors in _jobs():
        nr, nz = MESHES[size]
        grid = fem.Grid(eq, nr, nz, q=6)
        for n, parity in sectors:
            # _principal also applies the wall to both forms and the lift,
            # validates the root and calls Exp 22 energy.decompose in memory.
            row, mode = _principal(grid.assemble(n, parity, fem.CLOSURES[closure]), wall)
            name = mode_name(n, parity, size, wall, closure)
            data = ModeData(n, parity, wall, closure, nr, nz, row["gamma_tau"],
                            row["gamma"]*1e-6, eq.tau*1e6, eq.rc, eq.L, grid.x, sha)
            buf = BytesIO()
            save_mode(buf, data)
            files[name] = buf.getvalue()
            if size == 32 and wall == "tied" and closure == "std" and (n, parity) in SELECTED:
                plot_modes[n, parity] = mode
            key = dict(n=n, parity=parity, wall_bc=wall, closure=closure, n_fem=size,
                       nr=nr, nz=nz, file=name, baseline_sha=sha)
            lam = row["lambda0"]
            row["direct_error"] = max(abs(row[k]-lam) for k in ("rayleigh", "sum_energy", "curl_energy"))
            row["curvature_rel"] = abs(row["curvature_remainder"]/lam) if lam else np.inf
            spectrum.append(dict(key, q=grid.q, gamma_us=data.gamma_us, tau_us=data.tau_us,
                                 passed=_fem_gate(row), **_pick(row,
                                 "dof lambda0 gamma_tau branch residual w_asym k_asym direct_error curvature_rel")))
            energy.append(dict(key, **_pick(row,
                "lambda0 rayleigh bend bcomp pcomp gradp current sum_energy curl_energy direct_error "
                "magnetic_bending gas_compression magnetic_compression pressure_curvature "
                "curvature_remainder curvature_rel")))
            sample = compare.direct(mode)
            stats, midplane, _, _ = compare.summarize(sample, geom, odd=parity == "odd")
            polarization.append(dict(key, **_pick(stats, "fpsi fpar fphi X_constant X_radial X_axial"),
                                     **_pick(row, "kin_r kin_phi kin_z sol_inertia_share")))
            legs.extend(dict(key, **leg) for leg in _leg_rows(mode, sample, geom, midplane, roots))
    files["spectrum.csv"] = _csv(spectrum)
    files["mesh.csv"] = _csv(list(_mesh_rows(spectrum)))
    files["polarization.csv"] = _csv(polarization)
    files["energy.csv"] = _csv(energy)
    files["legs.csv"] = _csv(legs)
    files["structure.png"] = _structure_figure([plot_modes[s] for s in SELECTED])
    failed = [r["file"] for r in spectrum if not r["passed"]]
    maxima = {k: float(max(r[k] for r in spectrum))
              for k in ("residual", "w_asym", "k_asym", "direct_error", "curvature_rel")}
    return files, dict(passed=not failed, count=len(spectrum), failed=failed, maxima=maxima)


def _reference(files, eq, sha, n, parity, size):
    mode = load_mode(BytesIO(files[mode_name(n, parity, size)]))
    if ((mode.n, mode.parity, mode.wall_bc, mode.closure) != (n, parity, "tied", "std")
            or (mode.nr, mode.nz) != MESHES[size] or mode.baseline_sha != sha
            or (mode.rw_m, mode.lz_m, mode.tau_us) != (eq.rc, eq.L, eq.tau*1e6)
            or not np.isfinite(mode.x).all() or not mode.gamma_tau > 0):
        raise ValueError("Incompatible reference mode")
    return mode


def mass_overlap(system, velocity, displacement):
    """Compare free vectors only after fitting. Their nodal ordering is identical."""
    if velocity.shape != displacement.shape:
        raise ValueError("Same-mesh DOFs required")
    scale = system.norm(velocity) * system.norm(displacement)
    return float(abs(velocity @ (system.mass @ displacement)) / scale)


def _ivp_gate(row):
    return bool(row["fem_rel"] <= .01 and row["dt_rel"] <= .001
                and row["window_rel"] <= ivp.WINDOW_LIMIT and row["velocity_overlap"] >= .99)


def compare_ivp(eq, sha, files):
    rows = []
    for n, parity in SELECTED:
        system = ivp.setup(eq, n, parity)
        history = ivp.run_ivp(system)
        # The first use of mode data in this sector is after both independent fits.
        mode = _reference(files, eq, sha, n, parity, 16)
        for pair in history:
            coarse, fine = pair
            dt_rel = abs(coarse.gamma_tau / fine.gamma_tau - 1) if fine.gamma_tau else np.inf
            for run in pair:
                first, last = run.fits
                row = dict(n=n, parity=parity, wall_bc=mode.wall_bc, closure=mode.closure,
                           nr=mode.nr, nz=mode.nz, baseline_sha=sha, dt_tau=run.dt_tau,
                           steps=run.steps, end_tau=last.stop_tau, final=pair is history[-1],
                           start_tau=first.start_tau, split_tau=first.stop_tau,
                           gamma_tau_1=first.gamma_tau, gamma_tau_2=last.gamma_tau,
                           log_error_1=first.max_abs_log_residual,
                           log_error_2=last.max_abs_log_residual,
                           gamma_tau=run.gamma_tau, gamma_us=run.gamma_tau/(system.tau_s*1e6),
                           gamma_fem_tau=mode.gamma_tau, fem_rel=abs(run.gamma_tau/mode.gamma_tau-1),
                           dt_rel=dt_rel, window_rel=run.window_rel,
                           velocity_overlap=mass_overlap(system, run.velocity, mode.x))
                rows.append(dict(row, passed=_ivp_gate(row)))
        print(f"{n}{parity[0]}  {last.stop_tau:g} tau_A  IVP {fine.gamma_tau:.8f}  "
              f"FEM {mode.gamma_tau:.8f}  overlap {rows[-1]['velocity_overlap']:.8f}", flush=True)
    final = [r for r in rows if r["final"]]
    failed = [f"{r['n']}{r['parity'][0]} dt={r['dt_tau']}" for r in final if not r["passed"]]
    stats = dict(passed=not failed, failed=failed, count=len(final),
                 max_fem_rel=max(r["fem_rel"] for r in final),
                 max_dt_rel=max(r["dt_rel"] for r in final),
                 max_window_rel=max(r["window_rel"] for r in final),
                 min_velocity_overlap=min(r["velocity_overlap"] for r in final))
    return {"ivp.csv": _csv(rows)}, stats


def freeze_seeds(eq, sha, files):
    # The pilot, FEM reconstruction and IVP work without the particle loader.
    from .perturb import fit_constrained_seed

    tables, checks = {}, {}
    for label, n, parity, target in (("M1", 1, "odd", .95), ("M2", 2, "even", .90)):
        mode = _reference(files, eq, sha, n, parity, 32)
        table = fit_constrained_seed(eq, mode)
        overlap = table["mass_overlap"]
        error = abs(table["kin_z"] - table["kin_z_target"])
        passed = bool(overlap >= target and error <= .05)
        checks[label] = dict(passed=passed, mass_overlap=overlap, target=target,
                             kin_z_error=error, divergence_max=table["divergence_max"])
        tables[label] = table
    # Each entry can be passed directly as the loader's fit_table.
    return {"seeds.json": _json(tables)}, dict(passed=all(c["passed"] for c in checks.values()),
                                               **checks)


def _fingerprint(files):
    digest = hashlib.sha256()
    for name, blob in sorted(files.items()):
        digest.update(name.encode())
        digest.update(hashlib.sha256(blob).digest())
    return digest.hexdigest()


def _cached(directory, sha):
    """Reuse a partial run only with the same baseline and intact output sets."""
    path = directory / "local_verdict.json"
    if not path.is_file():
        return {}, {}
    previous = json.loads(path.read_text(encoding="utf-8"))
    if previous.get("baseline_sha") != sha:
        return {}, {}
    fem_files = [mode_name(n, p, size, wall, closure)
                 for size, wall, closure, sectors in _jobs() for n, p in sectors]
    fem_files.extend(("spectrum.csv", "energy.csv", "legs.csv", "polarization.csv",
                      "mesh.csv", "structure.png"))
    files, stages = {}, {}
    for stage, names in (("fem", fem_files), ("ivp", ["ivp.csv"]), ("seeds", ["seeds.json"])):
        check = previous.get(stage, {})
        if check.get("sha256") and all((directory / k).is_file() for k in names):
            subset = {k: (directory / k).read_bytes() for k in names}
            if _fingerprint(subset) == check["sha256"]:
                files.update(subset)
                stages[stage] = check
        if "fem" not in stages:
            break
    return files, stages


def compute(eq, sha, action="all", directory=RESULTS):
    """Build everything in memory before authorizing publication under the caps."""
    files, stages = {}, {}
    if action in ("ivp", "seeds"):
        files, stages = _cached(directory, sha)
    tasks = []
    if "fem" not in stages:
        tasks.append(("fem", build_fem))
    if action in ("all", "ivp"):
        tasks.append(("ivp", compare_ivp))
    if action in ("all", "seeds"):
        tasks.append(("seeds", freeze_seeds))
    for name, task in tasks:
        print(f"Running {name} on {BASELINE}", flush=True)
        try:
            subset, stats = task(eq, sha) if name == "fem" else task(eq, sha, files)
            stages[name] = dict(stats, sha256=_fingerprint(subset))
            files.update(subset)
        except (ArithmeticError, AssertionError, ImportError, ValueError, RuntimeError) as exc:
            stages[name] = dict(passed=False, error=f"{type(exc).__name__} {exc}")
            if name == "fem":
                break
    failed = [name for name, stage in stages.items() if not stage["passed"]]
    complete = all(k in stages for k in ("fem", "ivp", "seeds"))
    status = "FAIL" if failed else "PASS" if complete else "INCOMPLETE"
    verdict = dict(baseline=BASELINE, baseline_sha=sha, status=status,
                   passed=status == "PASS", failed=failed, **stages)
    return files, verdict


def package(files, verdict, directory=RESULTS):
    """Account for existing experiment files, replacements and the verdict itself."""
    sizes = {p: p.stat().st_size for p in directory.parent.rglob("*") if p.is_file()}
    sizes.update({directory / name: len(blob) for name, blob in files.items()})
    path = directory / "local_verdict.json"
    sizes.pop(path, None)
    mode_bytes = sum(size for p, size in sizes.items() if p.is_relative_to(directory / "modes"))
    subtotal = sum(sizes.values())
    verdict.update(mode_bytes=mode_bytes, total_bytes=subtotal)
    while True:
        blob = _json(verdict)
        if verdict["total_bytes"] == subtotal + len(blob):
            break
        verdict["total_bytes"] = subtotal + len(blob)
    if mode_bytes >= MODE_LIMIT or verdict["total_bytes"] >= TOTAL_LIMIT:
        raise ValueError(f"Exp 25 size limit exceeded ({mode_bytes} mode bytes, "
                         f"{verdict['total_bytes']} total bytes)")
    return {**files, "local_verdict.json": blob}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    for flag in ("pilot", "fem-only", "ivp", "seeds", "all"):
        group.add_argument("--"+flag, action="store_const", dest="action", const=flag)
    parser.set_defaults(action="all")
    action = parser.parse_args(argv).action
    g = baselines.load_baseline(BASELINE)
    sha = baselines.get_metadata(BASELINE)["sha256"]
    if action == "pilot":
        print(_json(dict(baseline=BASELINE, baseline_sha=sha, **ivp.pilot_ivp(g))).decode())
        return 0
    files, verdict = compute(V7Equilibrium(g), sha, action)
    output = package(files, verdict)
    for name, blob in output.items():
        path = RESULTS / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.is_file() or path.read_bytes() != blob:
            path.write_bytes(blob)
    print(output["local_verdict.json"].decode(), flush=True)
    return int(verdict["status"] == "FAIL")


if __name__ == "__main__":
    sys.exit(main())

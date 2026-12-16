"""Independent audit. Pin inputs, solver files and saved fields without rewriting any run."""
from pathlib import Path
from dataclasses import asdict
import subprocess
import hashlib
import argparse
import json
import re
import sys
import numpy as np

from cases4 import HERE, ROOT, OUT, RUNS
from extensions import plan
from data import directory,read,write_json,write_csv,file_hash,inspect_log,KEY_NS,cube
from preserve import verify
from compare4 import load,rows,series,legacy_checks


def input_map(location):
    pairs = {}
    for ln in (location/"inputs").read_text().splitlines():
        assignment = ln.partition("#")[0].strip()
        if not assignment:
            continue
        key,value = [x.strip() for x in assignment.split("=",1)]
        if key in pairs:
            raise ValueError(key)
        pairs[key] = value
    return pairs


def time_steps(directory,t):
    """Read both halves of every step, including any rejected substeps."""
    text = (directory/"warpx.log").read_text(errors="replace")
    records = re.findall(r"B-field update (1st|2nd) half: (\d+) accepted, (\d+) rejected substeps "
                         r"\(dt_sub_final/dt_half = ([\d.eE+-]+), m_substeps = (\d+)\)",text)
    n = int(round(t.duration_ns/t.dt_ns))
    if len(records)!=2*n:
        raise ValueError("Incomplete substep records "+t.name)
    for j,(half,accepted,rejected,ratio,sub) in enumerate(records):
        if (half!=("1st","2nd")[j%2] or int(accepted)*2!=t.sub or int(rejected)!=0
                or float(ratio)!=2/t.sub or int(sub)!=t.sub):
            raise ArithmeticError(f"Magnetic substep differs at step {j//2+1} in {t.name}")
    return dict(steps=n,magnetic_substeps=n*t.sub,dt_B_ns=t.dt_ns/t.sub,
                rejected_substeps=0,warnings_at_end="No recorded warnings." not in text.split("[ THE END ]")[-1])


def required_names():
    """The two v3 references and the actual v4 matrix, excluding unused presets."""
    main = {p+tail for p in ("smooth","hill") for tail in (
        "96_1600","64","80","112","_half","_half_2","_seed53","_seed101",
        "_paired","_jitter","_spread","64_body","64_same_particles")}
    extra = {"smooth80_body","smooth64_wide","smooth64_body_wide"}
    probes = {"smooth"+n+"_"+phase+size+"_"+sign
              for n,size in (("64",""),("80",""),("64","_half"),("64","_double"))
              for phase in ("sin","cos") for sign in ("plus","minus")}
    repeats = {p+s for p in ("hill","smooth") for s in ("_threads8","_jitter2")}
    axes = {"smooth96_body","hill80_body"}
    body = {f"smooth{n}_body_{phase}_{sign}" for n in (64,80)
            for phase in ("cos","sin") for sign in ("plus","minus")}
    matrix = main | extra | probes | repeats | axes | body
    if len(matrix)!=59 or not matrix.issubset(plan()):
        raise AssertionError("Inconsistent production and diagnostic plans")
    return matrix


def check_registered_files():
    """Compare immutable archive receipts with their copies under version control."""
    saved = json.loads(subprocess.check_output(["git","show","HEAD:v4/analysis/audit.json"],cwd=ROOT))
    if saved["reference_archive_sha256"]!=file_hash(ROOT/"v3"/"analysis"/"archive.json"):
        raise ValueError("v3 registration changed")
    for name,record in saved["runs"].items():
        if file_hash(RUNS/name/"complete.json")!=record["sha256_receipt"]:
            raise ValueError("Previously registered receipt changed for "+name)


def audit(t, deep=False):
    d = directory(t)
    cfg = read(d/"parameters.json")
    done = read(d/"complete.json")
    ref = input_map(t.parent())
    actual = input_map(d)
    diff = {k:actual[k] for k in actual if actual[k]!=ref[k]}
    if set(actual)!=set(ref) or cfg["inputs_sha256"]!=file_hash(d/"inputs"):
        raise ValueError("Unexpected input")
    allowed = {"amr.n_cell","amr.max_grid_size"} if t.cells!=96 else set()
    if t.factor=="boundary":
        allowed.update({"geometry.prob_lo","geometry.prob_hi"})
    half_box = getattr(t,"half_box",.8)
    for side,sign in (("lo",-1),("hi",1)):
        if [float(x) for x in actual["geometry.prob_"+side].split()]!=[sign*half_box]*3:
            raise ValueError("Unplanned box extent")
    if abs(cfg["dx_m"]-2*half_box/t.cells)>1.e-14:
        raise ValueError("Unplanned grid spacing")
    if t.dt_ns!=1.:
        allowed.update({"warpx.const_dt","max_step","snapshots.intervals","energy.intervals"})
    if t.sub!=4:
        allowed.add("hybrid_pic_model.substeps")
    if t.seed!=17:
        allowed.add("warpx.random_seed")
    if set(diff)!=allowed:
        raise ValueError((t.name,diff,allowed))
    if (int(actual["max_step"])*float(actual["warpx.const_dt"])*1.e9-1600)**2 > 1.e-16:
        raise ValueError(t.name)
    if (int(actual["hybrid_pic_model.substeps"])!=t.sub or int(actual["warpx.random_seed"])!=t.seed
        or actual["amr.n_cell"]!=" ".join([str(t.cells)]*3)
        or not np.isclose(float(actual["warpx.const_dt"])*1.e9,t.dt_ns,atol=1.e-12)):
        raise ValueError(t)
    data = load(t)
    actual_times = time_steps(d,t)
    if t.factor=="v3":
        legacy_checks(data)
        return
    ppc = getattr(t,"ppc",64)
    if (cfg["trial"]!=asdict(t) or cfg["ppc"]!=ppc or cfg["particles"]!=ppc*t.cells**3 or
            cfg["parent_inputs_sha256"]!=file_hash(t.parent()/"inputs") or done["verified_frames"]!=81 or
            done["full_ns"]!=list(KEY_NS)):
        raise ValueError("Parameter mismatch")
    if deep:
        verify(t)
    execution = read(d/"execution.json")
    if hasattr(t,"threads") and int(execution["threads"])!=t.threads:
        raise ValueError("Wrong thread count: "+t.name)
    if t.factor=="threads" and read(d/"loading.json")!=read(t.parent()/"loading.json"):
        raise ValueError("Initial particle sample changed: "+t.name)
    if t.method=="jitter" and read(d/"loading.json")["position_seed"]!=getattr(t,"position_seed",32452843):
        raise ValueError("Incorrect position seed: "+t.name)
    source = execution["revision"]
    for key,sha in cfg["sources"].items():
        content = subprocess.check_output(["git","show",source+":"+key],cwd=ROOT)
        if hashlib.sha256(content).hexdigest()!=sha:
            raise ValueError((t.name,source,key))
    checks = rows(d/"checks.csv")
    actual_steps = np.arange(81)*20/t.dt_ns
    if not np.array_equal(series(checks,"step"),actual_steps):
        raise ValueError("Incomplete list of checks")
    startup = read(d/"startup.json")
    diags = inspect_log(d,cfg)
    if (not np.all(diags["count"][:,2]==ppc*t.cells**3) or startup["max_relative_n_error"]>1.e-10 or
        (series(checks,"max_divB_Tpm")>1.e-8).any() or done["max_weight_drift"]>=1.e-9):
        raise ValueError(t.name)
    archive = dict(revision=source,inputs_delta=diff,trial=asdict(t),model=cfg["model"],
        loaded=read(d/"loading.json"),startup=startup,execution=execution,raw_bytes=done["bytes"],
        time_steps=actual_times,
        raw_files=len(done["files"]),sha256_receipt=file_hash(d/"complete.json"),
        min_density_m3=done["min_ni_m3"],max_divB_Tpm=done["max_divB_Tpm"],
        peak_B_T=done["peak_B_T"],max_weight_drift=done["max_weight_drift"])
    if t.factor in ("boundary","particle_number"):
        if t.factor=="boundary":
            ref = plan()[t.name.removesuffix("_wide")]
            original_load = read(directory(ref)/"loading.json")
            if archive["loaded"]["original"]!=original_load:
                raise ValueError("Interior particle load changed")
        else:
            ref = plan()[t.profile+"64"]
            if archive["loaded"]["sample96"]!=read(t.parent()/"loading.json"):
                raise ValueError("Fine-grid particle sample changed")
        x,old = cube(ref,0)
        y,new = cube(t,0)
        np.testing.assert_allclose(x,y,rtol=0,atol=2.e-14)
        archive["B0_max_diff_T"] = float(abs(old[:3]-new[:3]).max())
        archive["n0_max_relative_diff"] = float(abs(old[3]/new[3]-1).max())
        if archive["B0_max_diff_T"]>1.e-11 or archive["n0_max_relative_diff"]>1.e-11:
            raise ValueError("Initial fields changed in common volume")
    if t.factor=="controlled_n4":
        probe = read(d/"probe.json")
        if abs(probe["relative_weight_change"])>1.e-12 or abs(probe["max_fraction"]/t.amplitude-1)>.03:
            raise ValueError("Density perturbation mismatch")
        archive["probe"] = probe
        ref_name = t.profile+("96_1600" if t.cells==96 else str(t.cells))
        if getattr(t,"orientation","z")=="body":
            ref_name = t.profile+str(t.cells)+"_body"
            if probe["max_plane_fraction_change"]>1.e-12:
                raise ValueError("Ion count changed in tilted plane")
        ref = plan()[ref_name]
        _,old = cube(ref,0)
        _,new = cube(t,0)
        if not np.array_equal(old[:3],new[:3]):
            raise ValueError("Controlled density probe changed initial B")
    if t.cells==96 and not hasattr(t,"orientation") and t.factor!="controlled_n4":
        ref = next(r for r in plan().values() if r.factor=="v3" and r.profile==t.profile)
        _,old = cube(ref,0)
        _,new = cube(t,0)
        archive["B0_max_diff_T"] = float(abs(old[:3]-new[:3]).max())
        archive["n0_max_relative_diff"] = float(abs(old[3]/new[3]-1).max())
        if archive["B0_max_diff_T"]>1.e-13 or archive["n0_max_relative_diff"]>1.e-11:
            raise ValueError("Incorrect fields at time zero")
    return archive


def audit_all(deep,strict):
    if strict:
        check_registered_files()
    if deep and strict:
        subprocess.run([sys.executable,str(ROOT/"v3"/"archive.py")],cwd=ROOT,check=True)
    records = {}
    verified = set()
    for t in plan().values():
        path = directory(t)
        if not path.is_dir():
            continue
        if not (path/"complete.json").exists() or not (OUT/t.name/"modes.npz").exists():
            if strict:
                raise ValueError("Unfinished: "+t.name)
            continue
        result = audit(t,deep)
        verified.add(t.name)
        if result is not None:
            records[t.name] = result
        print(t.name,"checks passed",flush=True)
    if strict:
        cases = set(records)
        actual = {p.name for p in RUNS.iterdir() if p.is_dir()}
        if cases!=actual:
            raise ValueError(actual-cases)
        missing = sorted(required_names()-verified)
        if missing:
            raise ValueError(missing)
    write_json(OUT/"audit.json",dict(all_files_read=deep,verified_v3_archive=deep and strict,
        reference_archive_sha256=file_hash(ROOT/"v3"/"analysis"/"archive.json"),runs=records))
    print("v4 archived",len(records),"jobs",sum(r["raw_bytes"] for r in records.values()),"bytes")


if __name__=="__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--deep",action="store_true")
    cli.add_argument("--strict",action="store_true")
    args = cli.parse_args()
    audit_all(args.deep,args.strict)

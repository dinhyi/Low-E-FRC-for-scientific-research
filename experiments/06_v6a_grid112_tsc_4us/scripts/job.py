"""The production input must differ from the 1449658 deck on only the two grid lines."""
import sys,json,os,shutil,time
from pathlib import Path
import numpy as np
from tsc import ROOT, EXP, N, errors, read_plot
from v5 import prepare
P=EXP.parent/"02_v5_peripheral_hyper_resistivity_4us"
REFERENCE=EXP.parent/"03_v5_tsc_4us"/"runs/job-1449658"
BIN=P/"build/bin/warpx.3d"


def deck(zero):
    raw=(REFERENCE/"inputs").read_text()
    assert raw==(EXP/"scripts/inputs_1449658").read_text()
    assert raw.count("algo.particle_shape = 2")==1
    actual=raw.replace("amr.n_cell = 160 160 160","amr.n_cell = 112 112 112").replace("amr.max_grid_size = 80","amr.max_grid_size = 56")
    assert sum(a!=b for a,b in zip(raw.splitlines(),actual.splitlines()))==2
    if zero:
        actual=actual.replace("max_step = 8000","max_step = 0")
    return actual


def start(d,tmp,zero):
    cfg=json.loads((REFERENCE/"parameters.json").read_text())
    assert cfg["job"]=="1449658" and cfg["eta_H_ohm_m3"]==1e-9
    assert BIN.resolve()==Path(cfg["build"]["binary"]).resolve()
    assert os.access(BIN,os.X_OK) and (P/"build/READY").exists()
    job=os.environ["SLURM_JOB_ID"]
    assert d.name=="job-"+job and d.parent==EXP/("zero" if zero else "runs")
    validation=json.loads((tmp/"validation.json").read_text())
    prev=None
    if not zero:
        prev=(EXP/"zero.id").read_text().strip().split(';')[0]
        proof=json.loads((EXP/"zero"/("job-"+prev)/"verified.json").read_text())
        assert proof["passed"] and proof["job"]==prev and proof["blocks"]==validation["blocks"]
        assert proof["binary_stat"]==[BIN.stat().st_size,BIN.stat().st_mtime_ns]
        assert shutil.disk_usage(EXP).free>=800000000
    d.mkdir(parents=True)
    cfg.update(job=job,group="tsc112",cells=N,block_cells=N//2,dx_m=1.6/N,particles=N**3*64,
               initial_bytes=N**3*904,hall_estimate=cfg["hall_estimate"]*(N/160)**2,
               particle_crossing_estimate=cfg["particle_crossing_estimate"]*(N/160),control_job="1449658",initial_from_job=None,
               initial_directory="node-local temporary directory",particle_shape=2,
               zero_job=prev,steps=0 if zero else 8000,start_unix=time.time(),
               snapshot_steps=[0] if zero else [0,3200,4800,6400,8000],
               fields_bytes_estimate=(1 if zero else 5)*N**3*72,
               budget_bytes=800000000 if not zero else 8000000)
    prepare.write_json(d/"parameters.json",cfg)
    (d/"inputs").write_text(deck(zero),encoding="ascii")
    for f in ["loading.json","validation.json"]:
        shutil.copyfile(tmp/f,d/f)
    if zero:
        (tmp.parent/"zero-fields").mkdir()
        (d/"fields").symlink_to(tmp.parent/"zero-fields",target_is_directory=True)


def finish(d,tmp,zero):
    step,t,axes,data=read_plot(d/"fields/step000000",("rho",))
    assert step==0 and t==0
    for a in axes: np.testing.assert_allclose(a,(np.arange(N)+.5)*(1.6/N)-.8,atol=1e-15,rtol=0)
    # RhoFunctor deposits charge on nodes, then InterpolateMFForDiag averages
    # adjacent nodes onto each cell centre, including periodic duplicates.
    expected=np.load(tmp/"target.npy")
    for i in range(3):
        expected=(expected+np.roll(expected,-1,axis=i))*.5
    point=errors(data["rho"],expected)
    print("WarpX cell-centred rho [C/m^3]",point,flush=True)
    log=(d/"warpx.log").read_text(errors="replace")
    assert "HIP initialized with 8 devices." in log and "particles=89915392" in log
    assert "finalized" in log and "Unused ParmParse Variables:" not in log
    used=(d/"warpx_used_inputs").read_text()
    assert "algo.particle_shape = 2" in used
    assert all(np.loadtxt(d/"diags/reducedfiles/count.txt",ndmin=2)[0,2:4]==89915392)
    assert point["max_relative"]<2e-13 and point["relative_l2"]<1e-14
    if not zero:
        prepare.finish(d)
    report=dict(passed=True,job=os.environ["SLURM_JOB_ID"],vs_target=point,
                binary_stat=[BIN.stat().st_size,BIN.stat().st_mtime_ns],
                blocks=json.loads((d/"validation.json").read_text())["blocks"])
    prepare.write_json(d/"verified.json",report)


if __name__=="__main__":
    action,run,init,mode=sys.argv[1:]
    assert mode in ("zero","long")
    {"start":start,"finish":finish}[action](Path(run),Path(init),mode=="zero")

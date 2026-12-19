"""Run at V5 cluster root. Exact authorized paths only, never follow symlinks."""
from pathlib import Path
import subprocess as sp,sys,shutil,os
root=Path.cwd()
assert root.resolve()==Path.home()/'low_e_frc/v5'
def call(*args):return sp.check_output(args).decode().strip()
assert not call('squeue','-h','-u',os.environ['USER'])
refs=['build/bin/warpx.3d','experiments/02_v5_peripheral_hyper_resistivity_4us/build/bin/warpx.3d','experiments/14_v6_pec_e15_smoke/build/pec14']
sha=call('sha256sum',*refs)
print(call('date','-Is'),call('df','-PB1',str(Path.home())),sha,sep='\n')
targets=['experiments/01_v5_baseline_4us/runs/job-1447582/fields', 'experiments/02_v5_peripheral_hyper_resistivity_4us/runs/job-1448411/fields', 'experiments/04_v6a_body_diagonal_tsc_4us/runs/job-1450617/fields', 'experiments/05_v6b_smooth_tsc_4us/runs/job-1451220/fields', 'experiments/06_v6a_grid112_tsc_4us/runs/job-1455334/fields', 'experiments/07_v6a_low_density_tsc_4us/runs/job-1455369/fields', 'experiments/09_v6_a18_10_tsc_4us/runs/job-1457500/fields', 'experiments/14_v6_pec_e15_smoke/job-1465672', 'experiments/14_v6_pec_e15_smoke/job-1465684', 'experiments/14_v6_pec_e15_smoke/build/prefix-028a7a', 'experiments/14_v6_pec_e15_smoke/build/prefix-0c2c45', 'experiments/14_v6_pec_e15_smoke/build/prefix-8f91ba', 'experiments/14_v6_pec_e15_smoke/build/prefix-c13b43']
for rel in targets:
    p=root/rel
    assert p.resolve()==p and p.exists() and not p.is_symlink()
    assert all(not q.is_symlink() for q in p.rglob('*'))
    if p.name=='fields':
        assert all(q.name.startswith('step') and q.is_dir() for q in p.iterdir())
        assert all(q.is_dir() or q.name in ['Header','WarpXHeader','Cell_H','warpx_job_info','job_info'] or q.name.startswith('Cell_D_') for q in p.rglob('*')), [q.name for q in p.rglob('*') if q.is_file()][:20]
    print(call('du','-s','-B1',rel),call('du','-sb',rel).split()[0],flush=True)
if sys.argv[1:] == ['execute']:
    for rel in targets:
        p=root/rel
        assert p.resolve()==p and not p.is_symlink()
        if p.is_file():p.unlink()
        else:shutil.rmtree(p)
        print('removed',rel,flush=True)
    assert call('sha256sum',*refs)==sha
    print('verified 3 executables unchanged')
    print(call('df','-PB1',str(Path.home())))

"""Run only light post-processing, no scheduler or simulation."""
import remote20 as R
import hashlib,sys
steps=[0,3200,4800,6400,8000,10000,12000,14000,16000]
if 'send' in sys.argv:
    R.send(['extract_evolution.py'])
if 'run' in sys.argv:
    for j in range(0,len(steps),3):
        R.call('set -e; umask 077; env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONNOUSERSITE=1 nice -n 12 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$e/scripts/extract_evolution.py" '+' '.join(map(str,steps[j:j+3])))
if 'get' in sys.argv:
    files=['evolution/slice%d.npz'%k for k in steps]
    sums=R.call('cd "$e" && sha256sum '+' '.join(files))
    dst=R.exp/'results/evolution'
    dst.mkdir(exist_ok=True)
    folder=R.get(files)
    for f in files:
        name=f.split('/')[-1]
        data=(folder/name).read_bytes()
        assert hashlib.sha256(data).hexdigest()+'  '+f in sums
        (dst/name).write_bytes(data)
    (dst/'SHA256SUMS').write_text(sums.replace('  evolution/','  '),encoding='ascii')


"""Entrypoint. Use python -B scripts/run.py or python -B scripts/run.py audit."""
from pathlib import Path
import os
import sys
import subprocess

BASE = Path(__file__).resolve().parents[1]
BIN = Path(sys.executable).parent/'Library'/'bin'
if BIN.is_dir():
    os.environ['PATH'] = str(BIN)+os.pathsep+os.environ['PATH']
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var] = '1'
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
os.environ['MPLCONFIGDIR'] = str(BASE/'.mplcache')

def run(stage):
    print('Running',stage,flush=True)
    subprocess.run([sys.executable,'-B','-u',*stage.split()],cwd=BASE/'scripts',check=True)

if __name__=='__main__':
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE','0') not in ('','0'):
        raise RuntimeError('Assertions required for validation')
    if sys.argv[1:]==['audit']:
        run('audit.py')
    elif len(sys.argv)==1:
        for folder in ('results','fig'):
            (BASE/folder).mkdir(exist_ok=True)
        for stage in ('validate.py','equilibria.py','scan.py main','scan.py mesh',
                      'scan.py sensitivity','compare.py','secondary.py','plot.py','audit.py'):
            run(stage)
    else:
        raise SystemExit('usage: python -B scripts/run.py [audit]')

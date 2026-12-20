#!/bin/bash
set -eo pipefail
umask 077
e=experiments/19_v6_periodic_e15_tsc_4us
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 nice -n 10 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
if [ "$1" = test ];then
 py -c "import sys;sys.path.insert(0,'$e/scripts');import analyze;print(analyze.valid_count())"
 exit
fi
test -f "$e/job-$1/8000/verdict.json"
py "$e/scripts/analyze.py" "$1"
py "$e/scripts/polar.py" "$1"
touch "$e/compare/DONE"

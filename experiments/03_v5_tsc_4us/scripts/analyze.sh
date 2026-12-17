#!/usr/bin/env bash
set -euo pipefail
umask 077
e=experiments/03_v5_tsc_4us
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
job=$(cut -d';' -f1 "$e/long.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
test -s "$d/execution.json"
nice -n 12 "$py" -Bu "$e/scripts/analysis.py" "$d" "$e/analysis"
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$e/analysis" "$e/tsc.tar.gz"
df -PB1 .

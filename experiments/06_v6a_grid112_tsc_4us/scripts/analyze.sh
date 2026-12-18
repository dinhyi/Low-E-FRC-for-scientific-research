#!/usr/bin/env bash
set -euo pipefail
umask 077
e=experiments/06_v6a_grid112_tsc_4us
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
z=experiments/03_v5_tsc_4us/runs/job-1449658
out="$e/analysis"
if [[ ! -s "$out/160_history.csv" ]];then
    nice -n 12 "$py" -Bu "$e/scripts/project.py" 160 "$z"
fi
if [[ ${1:-} = control ]];then exit 0;fi
job=$(cut -d';' -f1 "$e/long.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
test -s "$d/execution.json"
if [[ ! -s "$out/112_history.csv" ]];then
    nice -n 12 "$py" -Bu "$e/scripts/project.py" 112 "$d"
fi
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$out" "$e/results.tar.gz"
sha256sum "$e/results.tar.gz"
df -PB1 .

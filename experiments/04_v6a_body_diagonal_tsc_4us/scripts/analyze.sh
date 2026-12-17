#!/usr/bin/env bash
# From deployed V5 root, once per fresh output folder.
set -euo pipefail
umask 077
e=experiments/04_v6a_body_diagonal_tsc_4us
z=experiments/03_v5_tsc_4us/runs/job-1449658
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
job=$(cut -d';' -f1 "$e/long.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
test -s "$d/execution.json"
cmp "$d/inputs" "$z/inputs"
out="$e/analysis"
for tag in z body;do
    run=$z
    if [[ $tag = body ]];then run=$d;fi
    if [[ ! -s $out/${tag}_diagnostics.csv ]];then
        nice -n 12 "$py" -Bu "$e/scripts/analysis.py" "$tag" "$out" "$run"
    fi
    if [[ ! -s $out/${tag}_overlap.csv ]];then
        nice -n 12 "$py" -Bu "$e/scripts/overlap.py" "$tag" "$out" "$run"
    fi
done
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$out" "$e/body.tar.gz"
sha256sum "$e/body.tar.gz"
df -PB1 .

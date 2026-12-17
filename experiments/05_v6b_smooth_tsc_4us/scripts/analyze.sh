#!/usr/bin/env bash
set -euo pipefail
umask 077
e=experiments/05_v6b_smooth_tsc_4us
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
job=$(cut -d';' -f1 "$e/long.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
z=experiments/03_v5_tsc_4us/runs/job-1449658
b=experiments/04_v6a_body_diagonal_tsc_4us/runs/job-1450617
test -s "$d/execution.json"
cmp "$d/inputs" "$z/inputs"
out="$e/analysis"
for tag in z body smooth; do
   run=$d
   if [[ $tag = z ]];then run=$z;elif [[ $tag = body ]];then run=$b;fi
   if [[ ! -s $out/${tag}_shape.csv ]];then
     nice -n 12 "$py" -Bu "$e/scripts/extra.py" "$tag" "$run"
   fi
done
if [[ ! -s "$out/smooth_diagnostics.csv" ]]; then
    nice -n 12 "$py" -Bu "$e/scripts/analysis.py" smooth "$out" "$d"
fi
if [[ ! -s "$out/smooth_overlap.csv" ]]; then
    nice -n 12 "$py" -Bu "$e/scripts/overlap.py" smooth "$out" "$d"
fi
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$out" "$e/smooth.tar.gz"
sha256sum "$e/smooth.tar.gz"
df -PB1 .

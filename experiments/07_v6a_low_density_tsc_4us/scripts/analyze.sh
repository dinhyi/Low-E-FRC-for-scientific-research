#!/usr/bin/env bash
set -euo pipefail
umask 077
e=experiments/07_v6a_low_density_tsc_4us
test "$PWD" = "$HOME/low_e_frc/v5"
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ref=experiments/03_v5_tsc_4us/runs/job-1449658
out="$e/analysis"
stage=${1:?ref, low, merge or all}
mkdir -p "$out"
if [[ $stage = ref ]]; then
    exec nice -n 12 "$py" -Bu "$e/scripts/compare.py" "$ref" - "$out" --case ref
fi
job=$(cut -d';' -f1 "$e/long.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
test -s "$d/execution.json"
test -s "$d/verified.json"
if [[ $stage = low ]]; then
    exec nice -n 12 "$py" -Bu "$e/scripts/compare.py" - "$d" "$out" --case low
fi
[[ $stage = merge || $stage = all ]]
nice -n 12 "$py" -Bu "$e/scripts/compare.py" "$ref" "$d" "$out" --case "$stage"
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$out" "$e/low_density.tar.gz"
sha256sum "$e/low_density.tar.gz"
df -PB1 .

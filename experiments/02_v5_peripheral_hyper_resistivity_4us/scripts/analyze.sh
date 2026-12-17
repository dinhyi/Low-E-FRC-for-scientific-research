#!/usr/bin/env bash
# Run once per group from the deployed V5 project root, after Slurm completion.
set -eo pipefail
umask 077
e=experiments/02_v5_peripheral_hyper_resistivity_4us
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
group=$1
[[ $group = eta3e-10 || $group = eta1e-9 ]]
job=$(cut -d';' -f1 "$e/$group.id")
[[ $job =~ ^[0-9]+$ ]]
d="$e/runs/job-$job"
grep -q "$group" "$d/parameters.json"
test -s "$d/execution.json"
mkdir -p "$e/analysis"
out="$e/analysis/$group"
nice -n 12 "$py" -Bu "$e/scripts/fields.py" "$d" "$out"
"$py" -B "$e/scripts/bundle.py" "$job" "$d" "$out" "$e/$group.tar.gz"
df -PB1 .

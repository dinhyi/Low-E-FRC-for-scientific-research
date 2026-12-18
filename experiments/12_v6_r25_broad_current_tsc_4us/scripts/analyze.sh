#!/bin/bash
# Run in deployed V5 root with a single CPU thread.
set -eo pipefail
umask 077
e=experiments/12_v6_r25_broad_current_tsc_4us
j=$(cut -d';' -f1 "$e/long.id")
run="$e/runs/job-$j"
test -s "$run/verified.json"
test "$(sacct -nPX -j "$j" -o State,ExitCode | head -1)" = 'COMPLETED|0:0'
mkdir -p "$e/analysis" "$e/results"
module load anaconda3/2023.09
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py="$HOME/low_e_frc/linux_v4/env/bin/python"
for name in compare12 reduce; do
    "$py" -Bu "$e/scripts/$name.py" R25 "$run"
done
"$py" -B "$e/scripts/flux_check.py" > "$e/results/flux_audit.csv"
python3 -Bu "$e/scripts/diagnose12.py"
python3 -Bu "$e/scripts/templates.py"
"$py" -B "$e/scripts/bundle.py" "$j" "$run" "$e/analysis" "$e/reports.tar.gz"
tar -czf "$e/structure.tar.gz" -C "$e/results" peaks.csv legs.csv fits.csv surfaces.csv fit_means.csv contours.npz crosscheck.csv flux_audit.csv
sha256sum "$e/"*.tar.gz
echo FINISHED

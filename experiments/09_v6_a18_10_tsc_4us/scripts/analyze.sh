#!/bin/bash
# Run at remote V5 root. Only existing snapshots are read.
set -euo pipefail
umask 077
e=experiments/09_v6_a18_10_tsc_4us
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py="$HOME/low_e_frc/linux_v4/env/bin/python"
j=$(cut -d';' -f1 "$e/long.id")
out="$e/analysis"
for tag in "$@";do
    case "$tag" in
      Hill) d=experiments/03_v5_tsc_4us/runs/job-1449658;;
      Smooth) d=experiments/05_v6b_smooth_tsc_4us/runs/job-1451220;;
      A18) d="$e/runs/job-$j";;
      *) exit 2;;
    esac
    test -s "$d/verified.json"
    nice -n 15 "$py" -Bu "$e/scripts/compare9.py" "$tag" "$d"
    echo "$tag done"
done
if [[ -s $out/A18_history.csv && -s $out/Hill_history.csv && -s $out/Smooth_history.csv ]];then
    "$py" -B "$e/scripts/bundle.py" "$j" "$e/runs/job-$j" "$out" "$e/reports.tar.gz"
    sha256sum "$e/reports.tar.gz"
fi

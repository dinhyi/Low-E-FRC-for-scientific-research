#!/usr/bin/env bash
# From the deployed V5 root. One allocation for validation, one for production.
set -euo pipefail
umask 077
e=experiments/12_v6_r25_broad_current_tsc_4us
mode=$1
test "$mode" = zero || test "$mode" = long
test ! -e "$e/$mode.id"
test "$(df -PB1 .|awk 'END{print $4}')" -ge 2400000000
test "$(df -Pi .|awk 'END{print $4}')" -gt 1000
if [[ $mode == zero ]];then
    duration=00:20:00
else
    duration=01:45:00
    j=$(cut -d';' -f1 "$e/zero.id")
    test -s "$e/zero/job-$j/verified.json"
    test "$(sacct -nPX -j "$j" -o State,ExitCode | head -1)" = 'COMPLETED|0:0'
    test "$(df -PB1 .|awk 'END{print $4}')" -ge 2400000000
fi
bash -n "$e/scripts/run.sbatch"
mkdir "$e/submitted-$mode"
sbatch --parsable --time="$duration" --time-min="$duration" --job-name="R25-$mode" "$e/scripts/run.sbatch" "$mode" | tee "$e/$mode.id"
squeue -u "$USER"

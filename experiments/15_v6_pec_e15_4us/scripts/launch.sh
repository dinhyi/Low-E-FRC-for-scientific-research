#!/bin/bash
set -euo pipefail
umask 077
e=experiments/15_v6_pec_e15_4us
case $1 in
 gate) t=00:25:00;;
 long) test -s "$e/pass.json";t=01:40:00;;
 *) exit 2;;
esac
mkdir "$e/request-$1"
sbatch --parsable -J "PEC15-$1" --time="$t" --time-min="$t" "$e/scripts/run.sbatch" "$1" | tee "$e/request-$1/id"
squeue -u "$USER"

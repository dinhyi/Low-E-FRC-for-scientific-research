#!/bin/bash
set -euo pipefail
umask 077
e=experiments/18_v6_pec_e15_close_wall_mirror_4us
case $1 in
 gate) t=00:40:00;;
 long) test -s "$e/pass.json";t=01:40:00;;
 *) exit 2;;
esac
mkdir "$e/request-$1"
sbatch --parsable -J "PEC18-$1" --time="$t" --time-min="$t" "$e/scripts/run.sbatch" "$1" | tee "$e/request-$1/id"
squeue -u "$USER"

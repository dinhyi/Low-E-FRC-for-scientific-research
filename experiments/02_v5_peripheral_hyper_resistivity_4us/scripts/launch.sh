#!/usr/bin/env bash
# Execute once at the deployed project root. No writes to V5.
set -eo pipefail
umask 077
e=experiments/02_v5_peripheral_hyper_resistivity_4us
py="$HOME/low_e_frc/linux_v4/env/bin/python"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash -n "$e/scripts/submit.sbatch"
test -f "$e/build/READY"
for group in eta3e-10 eta1e-9; do
    test ! -e "$e/$group.id"
    "$py" -B "$e/scripts/setup.py" check "$group"
done
df -PB1 .
test "$(df -PB1 . | awk 'END{print $4}')" -gt 3900000000
test "$(df -Pi . | awk 'END{print $4}')" -gt 1000
mkdir "$e/launch-once"
for group in eta3e-10 eta1e-9; do
    sbatch --parsable --job-name="V5-$group" "$e/scripts/submit.sbatch" "$group" | tee "$e/$group.id"
done
squeue -u "$USER"

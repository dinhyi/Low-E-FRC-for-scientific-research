#!/usr/bin/env bash
#SBATCH --job-name=v7-e25
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=00:50:00
#SBATCH --output=v7/runs/slurm-%j.out
#SBATCH --error=v7/runs/slurm-%j.err
# Exp 25 production case runner (4800 steps = 2.4 us, 0.20 us snapshots, /dev/shm in-situ).
# Usage: sbatch v7/hpc/run_exp25.sbatch <CASE> <out_parent>
set -eo pipefail
umask 077
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -d ${SLURM_SUBMIT_DIR:-} && $# == 2 ]] || exit 2
cd "$SLURM_SUBMIT_DIR"
root=$PWD
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

case_name=$1
out_parent=$(realpath -m -- "$2")
table="$root/v7/baselines/V7-SW.npz"
seed_json="$root/experiments/25_v7_sw_linear_verification/seeds/${case_name}.json"
bin="$root/v7/build/pec7_drift"
sha256sum -c "$root/v7/build/pec7_drift.sha256"

python="$HOME/low_e_frc/linux_v4/env/bin/python"
test -x "$python" && test -x "$bin" && test -f "$table" && test -f "$seed_json" || exit 2
test "$(df -PB1 /dev/shm | awk 'END{print $4}')" -gt 35000000000
test "$(df -PB1 . | awk 'END{print $4}')" -gt 100000000

mkdir -p "$out_parent"
out="$out_parent/${case_name}-${SLURM_JOB_ID}"
mkdir "$out"
sha256sum "$table" "$bin" "$seed_json" > "$out/manifest.sha256"

work=$(mktemp -d "/dev/shm/frc-v7e25-${SLURM_JOB_ID}-XXXXXXXX")
cleanup() {
    if [[ "$work" == /dev/shm/frc-v7e25-"$SLURM_JOB_ID"-???????? && -O "$work" && ! -L "$work" ]]; then
        rm -rf -- "$work"
    fi
}
trap cleanup EXIT

py() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 \
        "$python" -B "$@"
}

export LOW_E_FRC_INIT="$work/init"
date -Is
py -m v7.loading prepare "$table" "$work" --allow-large --loader pec7_drift \
    --grid 128 128 160 --stage long --seed-json "$seed_json" \
    --nsteps 4800 --snap-stride 400 --monitor-stride 100
cp "$work"/{stats.json,inputs} "$out/"

(
    cd "$work"
    set +e
    mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$bin" inputs > warpx.log 2>&1
    rc=$?
    set -e
    echo "$rc" > "$out/exit"
    tail -120 warpx.log > "$out/warpx-tail.log"
    grep -E 'STEP [0-9]+ ends\.|B-field update|AMReX \(26\.11\) finalized|initialized:' warpx.log > "$out/steps.txt" || true
    cp -r diags/reducedfiles "$out/" 2>/dev/null || true
    test "$rc" -eq 0
    grep -q 'PEC7_DRIFT initialized:' warpx.log
    grep -q 'AMReX (26.11) finalized' warpx.log
    if grep -qE 'Unused ParmParse Variables:|amrex::Abort' warpx.log; then exit 1; fi
    test "$(sort -u device.*.txt | wc -l)" -eq 8
)

sha256sum -c "$out/manifest.sha256"
py -m v7.analysis25_26 exp25 "$table" "$work" "$out" --case "$case_name" --workers 4 --allow-large
date -Is
echo "EXP25_DONE case=$case_name job=$SLURM_JOB_ID"

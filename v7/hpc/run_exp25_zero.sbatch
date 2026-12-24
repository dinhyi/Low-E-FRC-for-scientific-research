#!/usr/bin/env bash
#SBATCH --job-name=v7-e25-zero
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=00:25:00
#SBATCH --output=v7/runs/slurm-%j.out
#SBATCH --error=v7/runs/slurm-%j.err
# Batched Exp 25 zero-step gate: pec14 ref + pec7_drift (C0, C1, C3, M3p, M1p, M2p).
# Usage: sbatch v7/hpc/run_exp25_zero.sbatch <out_parent>
set -eo pipefail
umask 077
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -d ${SLURM_SUBMIT_DIR:-} && $# == 1 ]] || exit 2
cd "$SLURM_SUBMIT_DIR"
root=$PWD
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

table="$root/v7/baselines/V7-SW.npz"
out_parent=$(realpath -m -- "$1")
bin_p14="$root/experiments/14_v6_pec_e15_smoke/build/pec14"
bin_drift="$root/v7/build/pec7_drift"
echo "7c79a194a496cfc2307c2fee2a0feff53fe1abc4822eb0fd15536a72ef897f61  $bin_p14" | sha256sum -c -
sha256sum -c "$root/v7/build/pec7_drift.sha256"

python="$HOME/low_e_frc/linux_v4/env/bin/python"
test -x "$python" && test -f "$table" || exit 2
test "$(df -PB1 /dev/shm | awk 'END{print $4}')" -gt 20000000000
test "$(df -PB1 . | awk 'END{print $4}')" -gt 100000000

out="$out_parent/zero-${SLURM_JOB_ID}"
mkdir -p "$out"
sha256sum "$table" "$bin_p14" "$bin_drift" > "$out/manifest.sha256"

prefix="/dev/shm/frc-v7z-${SLURM_JOB_ID}"
cleanup() {
    for d in "${prefix}"-*; do
        if [[ -d "$d" && -O "$d" && ! -L "$d" ]]; then
            rm -rf -- "$d"
        fi
    done
}
trap cleanup EXIT

py() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 \
        "$python" -B "$@"
}

run_case() {
    local label=$1 loader=$2 bin=$3 banner=$4 seed_arg=$5 keep_work=$6
    local work="${prefix}-${label}"
    mkdir -p "$work" "$out/$label"
    echo "=== ZERO CASE $label ($loader) $(date -Is) ==="
    local prep_cmd=(-m v7.loading prepare "$table" "$work" --allow-large --loader "$loader" --grid 128 128 160 --stage zero)
    local chk_cmd=(-m v7.loading check "$table" "$work" --allow-large --loader "$loader" --grid 128 128 160 --stage zero)
    if [[ -n "$seed_arg" ]]; then
        prep_cmd+=(--seed-json "$seed_arg")
        chk_cmd+=(--seed-json "$seed_arg")
    fi
    if [[ "$loader" == pec7_drift && "$label" != C0 ]]; then
        chk_cmd+=(--c0-work "${prefix}-C0")
    fi
    py "${prep_cmd[@]}"
    cp "$work"/{stats.json,inputs} "$out/$label/"
    (
        cd "$work"
        export LOW_E_FRC_INIT="$work/init"
        set +e
        mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$bin" inputs > warpx.log 2>&1
        rc=$?
        set -e
        echo "$rc" > "$out/$label/exit"
        tail -80 warpx.log > "$out/$label/warpx-tail.log"
        test "$rc" -eq 0
        grep -q "$banner" warpx.log
        grep -q 'AMReX (26.11) finalized' warpx.log
        if grep -qE 'Unused ParmParse Variables:|amrex::Abort' warpx.log; then exit 1; fi
        test "$(sort -u device.*.txt | wc -l)" -eq 8
    )
    py "${chk_cmd[@]}"
    cp "$work/zero.json" "$out/$label/"
    if [[ "$keep_work" != 1 ]]; then
        rm -rf -- "$work"
    fi
}

seed_dir="$root/experiments/25_v7_sw_linear_verification/seeds"
run_case pec14 pec14 "$bin_p14" 'PEC14 initialized:' '' 0
run_case C0 pec7_drift "$bin_drift" 'PEC7_DRIFT initialized:' "$seed_dir/C0.json" 1
for c in C1 C3 M3p M1p M2p; do
    run_case "$c" pec7_drift "$bin_drift" 'PEC7_DRIFT initialized:' "$seed_dir/${c}.json" 0
done

echo "EXP25_ZERO_ALL_PASSED job=$SLURM_JOB_ID $(date -Is)"

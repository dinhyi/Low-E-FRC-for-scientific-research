#!/usr/bin/env bash
#SBATCH --job-name=v7-stage
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --output=v7/runs/slurm-%j.out
#SBATCH --error=v7/runs/slurm-%j.err
# Unified Phase 2 stage runner (zero | gate | long) with 100% /dev/shm heavy I/O.
# Usage: sbatch [--time=00:25:00|01:30:00] v7/hpc/run_stage.sbatch <table.npz> <out_dir> <mode> <loader> <nx> <ny> <nz>
set -eo pipefail
umask 077
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -d ${SLURM_SUBMIT_DIR:-} && $# == 7 ]] || exit 2
cd "$SLURM_SUBMIT_DIR"
root=$PWD
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

table=$(realpath -e -- "$1")
out_parent=$(realpath -m -- "$2")
mode=$3
loader=$4
nx=$5; ny=$6; nz=$7

case "$mode" in
  zero|gate|long) ;;
  *) echo "bad mode: $mode" >&2; exit 2 ;;
esac
case "$loader" in
  pec14)
    bin="$root/experiments/14_v6_pec_e15_smoke/build/pec14"
    echo "7c79a194a496cfc2307c2fee2a0feff53fe1abc4822eb0fd15536a72ef897f61  $bin" | sha256sum -c -
    banner='PEC14 initialized:'
    ;;
  pec7)
    bin="$root/v7/build/pec7"
    test -f "$root/v7/build/pec7.sha256" && sha256sum -c "$root/v7/build/pec7.sha256"
    banner='PEC7 initialized:'
    ;;
  *) echo "bad loader: $loader" >&2; exit 2 ;;
esac

python="$HOME/low_e_frc/linux_v4/env/bin/python"
test -x "$python" && test -x "$bin" && test -f "$table" || exit 2
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME "$python" -B -c 'import sys,tomllib,numpy,scipy; assert sys.version_info >= (3,11) and __debug__'

min_shm=10000000000
if [[ "$mode" != zero ]]; then min_shm=35000000000; fi
test "$(df -PB1 /dev/shm | awk 'END{print $4}')" -gt "$min_shm"
test "$(df -PB1 . | awk 'END{print $4}')" -gt 100000000

mkdir -p "$out_parent"
out="$out_parent/${mode}-${SLURM_JOB_ID}"
mkdir "$out"
sha256sum "$table" "$bin" > "$out/manifest.sha256"

work=$(mktemp -d "/dev/shm/frc-v7-$SLURM_JOB_ID-XXXXXXXX")
cleanup() {
    if [[ "$work" == /dev/shm/frc-v7-"$SLURM_JOB_ID"-???????? && -O "$work" && ! -L "$work" ]]; then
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
py -m v7.loading prepare "$table" "$work" --allow-large --loader "$loader" --grid "$nx" "$ny" "$nz" --stage "$mode"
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
    grep -q "$banner" warpx.log
    grep -q 'AMReX (26.11) finalized' warpx.log
    if grep -qE 'Unused ParmParse Variables:|amrex::Abort' warpx.log; then exit 1; fi
    test "$(sort -u device.*.txt | wc -l)" -eq 8
)

sha256sum -c "$out/manifest.sha256"
if [[ "$mode" == zero ]]; then
    py -m v7.loading check "$table" "$work" --allow-large --loader "$loader" --grid "$nx" "$ny" "$nz"
    cp "$work/zero.json" "$out/"
else
    py -m v7.analysis "$mode" "$table" "$work" "$out" --allow-large --grid "$nx" "$ny" "$nz"
fi
date -Is
echo "STAGE_DONE mode=$mode job=$SLURM_JOB_ID"

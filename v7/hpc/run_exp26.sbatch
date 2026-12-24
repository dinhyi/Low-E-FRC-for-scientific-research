#!/usr/bin/env bash
#SBATCH --job-name=v7-e26-8us
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=02:15:00
#SBATCH --output=v7/runs/slurm-%j.out
#SBATCH --error=v7/runs/slurm-%j.err
# Exp 26: Standard unperturbed V7-SW 8.0 us lifetime (16000 steps, 0.25 us snapshots, original pec14).
# Usage: sbatch v7/hpc/run_exp26.sbatch <out_parent>
set -eo pipefail
umask 077
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -d ${SLURM_SUBMIT_DIR:-} && $# == 1 ]] || exit 2
cd "$SLURM_SUBMIT_DIR"
root=$PWD
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

out_parent=$(realpath -m -- "$1")
table="$root/v7/baselines/V7-SW.npz"
bin="$root/experiments/14_v6_pec_e15_smoke/build/pec14"
echo "7c79a194a496cfc2307c2fee2a0feff53fe1abc4822eb0fd15536a72ef897f61  $bin" | sha256sum -c -

python="$HOME/low_e_frc/linux_v4/env/bin/python"
test -x "$python" && test -x "$bin" && test -f "$table" || exit 2
test "$(df -PB1 /dev/shm | awk 'END{print $4}')" -gt 35000000000
test "$(df -PB1 . | awk 'END{print $4}')" -gt 200000000

mkdir -p "$out_parent"
out="$out_parent/long8us-${SLURM_JOB_ID}"
mkdir "$out"
sha256sum "$table" "$bin" > "$out/manifest.sha256"

work=$(mktemp -d "/dev/shm/frc-v7e26-${SLURM_JOB_ID}-XXXXXXXX")
cleanup() {
    if [[ "$work" == /dev/shm/frc-v7e26-"$SLURM_JOB_ID"-???????? && -O "$work" && ! -L "$work" ]]; then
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
py -m v7.loading prepare "$table" "$work" --allow-large --loader pec14 \
    --grid 128 128 160 --stage long --nsteps 16000 --snap-stride 500 --monitor-stride 100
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
    grep -q 'PEC14 initialized:' warpx.log
    grep -q 'AMReX (26.11) finalized' warpx.log
    if grep -qE 'Unused ParmParse Variables:|amrex::Abort' warpx.log; then exit 1; fi
    test "$(sort -u device.*.txt | wc -l)" -eq 8
)

sha256sum -c "$out/manifest.sha256"
echo "SHM_BEFORE_POST=$(du -sb "$work" | awk '{print $1}')"
py -m v7.analysis25_26 exp26 "$table" "$work" "$out" --workers 4 --allow-large
date -Is
echo "EXP26_DONE job=$SLURM_JOB_ID"

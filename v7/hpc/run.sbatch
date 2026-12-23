#!/usr/bin/env bash
#SBATCH --job-name=v7-zero
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=00:20:00
#SBATCH --output=v7/runs/slurm-%j.out
#SBATCH --error=v7/runs/slurm-%j.err
# Phase 2, pec14 only. Submit explicitly from the remote project root.
set -eo pipefail
umask 077
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -d ${SLURM_SUBMIT_DIR:-} && $# == 2 ]] || exit 2
cd "$SLURM_SUBMIT_DIR"
root=$PWD
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
table=$(realpath -e -- "$1")
parent=$(realpath -e -- "$2")
[[ "$parent" == "$root/v7/runs" || "$parent" == "$root/v7/runs/"* ]] || exit 2
out="$parent/zero-$SLURM_JOB_ID"
bin="$root/experiments/14_v6_pec_e15_smoke/build/pec14"
python="$HOME/low_e_frc/linux_v4/env/bin/python"
test -x "$python" && test -x "$bin" && test -f "$table" || exit 2
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME "$python" -B -c 'import sys,tomllib,numpy,scipy
assert sys.version_info >= (3,11) and __debug__'
echo "7c79a194a496cfc2307c2fee2a0feff53fe1abc4822eb0fd15536a72ef897f61  $bin" | sha256sum -c -
test "$(df -PB1 /dev/shm | awk 'END{print $4}')" -gt 8000000000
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
        "$python" -B -m v7.loading "$1" "$table" "$work" --allow-large
}
export LOW_E_FRC_INIT="$work/init"
py prepare
cp "$work"/{stats.json,inputs} "$out/"
(
    cd "$work"
    mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$bin" inputs >warpx.log 2>&1 || {
        tail -40 warpx.log >&2
        exit 1
    }
    grep -q 'PEC14 initialized:' warpx.log
    grep -q 'AMReX (26.11) finalized' warpx.log
    if grep -qE 'Unused ParmParse Variables:|amrex::Abort' warpx.log; then exit 1; fi
    test "$(sort -u device.*.txt | wc -l)" -eq 8
    tail -80 warpx.log > "$out/warpx-tail.log"
)
sha256sum -c "$out/manifest.sha256"
if ! py check; then
    if [[ -s "$work/zero.json" ]]; then cp "$work/zero.json" "$out/"; fi
    exit 1
fi
cp "$work/zero.json" "$out/"

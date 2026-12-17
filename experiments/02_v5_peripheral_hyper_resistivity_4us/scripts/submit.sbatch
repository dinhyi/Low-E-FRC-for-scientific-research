#!/usr/bin/env bash
#SBATCH --job-name=V5-eta
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=01:15:00
#SBATCH --time-min=01:15:00
#SBATCH --output=experiments/02_v5_peripheral_hyper_resistivity_4us/slurm-%j.out
#SBATCH --error=experiments/02_v5_peripheral_hyper_resistivity_4us/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$(pwd -P)
[[ "$root" == "$(cd "$HOME/low_e_frc/v5" && pwd -P)" && $SLURM_NNODES == 1 && $SLURM_NTASKS == 8 ]]
source "$root/v5/env.sh"
set -u
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
exp="$root/experiments/02_v5_peripheral_hyper_resistivity_4us"
binary="$exp/build/bin/warpx.3d"
run="$exp/runs/job-$SLURM_JOB_ID"
check() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$exp/scripts/setup.py" "$1" "$group"
}
group="${1:?choose eta3e-10 or eta1e-9}"
check start
(
    cd "$run"
    module list > modules.txt 2>&1
    mpirun --version > mpi.txt
    ldd "$binary" > libraries.txt
    if grep -F 'not found' libraries.txt; then exit 3; fi
    export LOW_E_FRC_INIT="$root/runs/job-1438721/initial"
    echo "Starting 8000 steps at $(date -Is)"
    mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$binary" inputs > warpx.log 2>&1 || {
        tail -60 warpx.log
        exit 1
    }
)
check finish
echo "Finished at $(date -Is)"

#!/usr/bin/env bash
#SBATCH --job-name=Hill-dt05
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=00:25:00
#SBATCH --time-min=00:25:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$(pwd -P)
[[ "$root" == "$(cd "$HOME/low_e_frc/v5" && pwd -P)" && $SLURM_NNODES == 1 && $SLURM_NTASKS == 8 ]]
source "$root/v5/env.sh"
set -u
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
binary="$root/build/bin/warpx.3d"
run="$root/runs/job-$SLURM_JOB_ID"
python_bin="$HOME/low_e_frc/linux_v4/env/bin/python"
check() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$python_bin" -Bu "$root/v5/time_step_A/step.py" "$1"
}
check start
cd "$run"
module list > modules.txt 2>&1
mpirun --version > mpi.txt
ldd "$binary" > libraries.txt
if grep -F 'not found' libraries.txt; then exit 3; fi
export LOW_E_FRC_INIT="$root/runs/job-1438721/initial"
echo "Starting A, dt=0.5 ns from step zero at $(date -Is)"
mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$binary" inputs > warpx.log 2>&1 || {
    tail -60 warpx.log
    exit 1
}
check finish
echo "Finished at $(date -Is)"

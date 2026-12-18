#!/usr/bin/env bash
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=01:45:00
#SBATCH --time-min=01:45:00
#SBATCH --output=experiments/12_v6_r25_broad_current_tsc_4us/slurm-%j.out
#SBATCH --error=experiments/12_v6_r25_broad_current_tsc_4us/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$(pwd -P)
test "$root" = "$HOME/low_e_frc/v5"
source "$root/v5/env.sh"
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
e="$root/experiments/12_v6_r25_broad_current_tsc_4us"
bin="$root/experiments/02_v5_peripheral_hyper_resistivity_4us/build/bin/warpx.3d"
mode=$1
case "$mode" in
    zero) area=zero;;
    long) area=runs;;
    *) exit 2;;
esac
d="$e/$area/job-$SLURM_JOB_ID"
test "$SLURM_NNODES" = 1 && test "$SLURM_NTASKS" = 8 || exit 2
df -PB1 "$HOME" /dev/shm
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 10000000000
localdir=$(mktemp -d "/dev/shm/tsc-$SLURM_JOB_ID-XXXXXXXX")
cleanup(){
    if [[ "$mode" == zero && -L "$d/fields" && "$(readlink "$d/fields")" == "$localdir/zero-fields" ]];then unlink "$d/fields";fi
    if [[ "$localdir" == /dev/shm/tsc-"$SLURM_JOB_ID"-???????? && -O "$localdir" ]];then
        env -u LD_LIBRARY_PATH -u PYTHONPATH "$HOME/low_e_frc/linux_v4/env/bin/python" -B -c 'import sys,shutil;shutil.rmtree(sys.argv[1])' "$localdir"
    fi
}
trap cleanup EXIT
export LOW_E_FRC_INIT="$localdir/initial"
py(){
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"
}
date -Is
py "$e/scripts/tsc.py" generate "$LOW_E_FRC_INIT"
py "$e/scripts/job.py" start "$d" "$LOW_E_FRC_INIT" "$mode"
date -Is
(
    cd "$d"
    mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$bin" inputs > warpx.log 2>&1 || {
        tail -40 warpx.log; exit 1
    }
)
py "$e/scripts/job.py" finish "$d" "$LOW_E_FRC_INIT" "$mode"
date -Is

#!/usr/bin/env bash
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --time=00:10:00
#SBATCH --time-min=00:10:00
#SBATCH --output=experiments/14_v6_pec_e15_smoke/slurm-%j.out
#SBATCH --error=experiments/14_v6_pec_e15_smoke/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$PWD
e="$root/experiments/14_v6_pec_e15_smoke"
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
test -f "$e/build/READY"
test "$(df -PB1 "$HOME"|awk 'END{print $4}')" -gt 200000000
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 10000000000
dir=$e/job-$SLURM_JOB_ID
mkdir "$dir"
cd "$dir"
work=$(mktemp -d "/dev/shm/pec14-$SLURM_JOB_ID-XXXXXXXX")
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
cleanup(){
 if [[ "$work" == /dev/shm/pec14-"$SLURM_JOB_ID"-???????? && -O "$work" ]];then
    py -c 'import sys,shutil;shutil.rmtree(sys.argv[1])' "$work"
 fi
}
trap cleanup EXIT
export LOW_E_FRC_INIT="$work/init"
date -Is
py "$e/scripts/load14.py" "$LOW_E_FRC_INIT"
cp "$LOW_E_FRC_INIT"/{stats.json,raw.npy,target.npy} "$work/"
cp "$work/stats.json" .
cat stats.json
for steps in 0 10;do
 date -Is
 mkdir "$work/$steps"; cd "$work/$steps"
 sed "s/^max_step = 0$/max_step = $steps/" "$e/scripts/inputs" > inputs
 grep -qx "max_step = $steps" inputs
 mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$e/build/pec14" inputs > "$dir/warp$steps.log" 2>&1 || { tail -45 "$dir/warp$steps.log";exit 1; }
 echo "max_step=$steps exit=0"
 mkdir "$dir/$steps";cp -r diags inputs device.* "$dir/$steps/"
 if [[ $steps == 10 ]];then test "$(ls native_10_*.bin|wc -l)" -eq 8;else test "$(ls native_0_*.bin|wc -l)" -eq 8;fi
done
cd "$root"
py "$e/scripts/diagnose.py" "$work" > "$dir/reduction.txt"
cp -r "$work/summary" "$dir/"
df -PB1 "$HOME";date -Is

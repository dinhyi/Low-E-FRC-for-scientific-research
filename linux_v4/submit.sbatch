#!/usr/bin/env bash
#SBATCH --job-name=Hill112-check
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:1
#SBATCH --time=00:30:00
#SBATCH --time-min=00:30:00
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
python_bin="$PWD/env/bin/python"
test -x "$python_bin"
test "$SLURM_NTASKS" = 1
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK" OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONHOME PYTHONPATH
run_dir="$PWD/runs/job-$SLURM_JOB_ID"
mkdir -p "$PWD/runs"
mkdir "$run_dir"
echo "Start $(date -Is) | one CPU process, $OMP_NUM_THREADS threads | $run_dir"
"$python_bin" -u linux_v4/replay.py --run "$run_dir/run" > "$run_dir/warpx.log" 2>&1 || {
    tail -60 "$run_dir/warpx.log"
    exit 1
}
grep -Fq 'STEP 120 ends.' "$run_dir/warpx.log"
grep -Fq 'finalized' "$run_dir/warpx.log"
if grep -Eq 'amrex::Abort|Unused ParmParse Variables:' "$run_dir/warpx.log"; then
    tail -60 "$run_dir/warpx.log"
    exit 1
fi
echo "Compare $(date -Is)"
"$python_bin" -u linux_v4/compare.py --run "$run_dir/run" --out "$run_dir/results" > "$run_dir/compare.log"
echo "Completed $(date -Is)"

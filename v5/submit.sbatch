#!/usr/bin/env bash
#SBATCH --job-name=Hill-HIP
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
# From $HOME/low_e_frc/v5: sbatch --parsable v5/submit.sbatch [cells [duration_ns [dt_ns]]]
# Default: 160^3 for 1600 ns at 0.5 ns. Historical long comparison: 160 1600 1.
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$(pwd -P)
[[ $root == "$(cd "$HOME/low_e_frc/v5" && pwd -P)" ]] || { echo "Wrong project root" >&2; exit 2; }
[[ ${SLURM_NNODES:-0} == 1 && ${SLURM_NTASKS:-0} == 8 ]] || { echo "Expected one node and eight ranks" >&2; exit 2; }
[[ $# -le 3 ]] || { echo "Expected cells, duration in ns and main step in ns" >&2; exit 2; }
cells=${1:-160}
source "$root/v5/env.sh"
set -u
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python_bin="$HOME/low_e_frc/linux_v4/env/bin/python"
binary="$root/build/bin/warpx.3d"
run_dir="$root/runs/job-$SLURM_JOB_ID"
test -x "$binary" && test -x "$python_bin" || { echo "Missing HIP executable or preprocessing Python" >&2; exit 2; }

# Use the isolated scientific Python libraries only in the preprocessing and analysis processes.
run_python() {
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$python_bin" -Bu "$@"
}
options=()
if (( $# >= 2 )); then options+=(--duration-ns "$2"); fi
if (( $# >= 3 )); then options+=(--dt-ns "$3"); fi
if [[ -n ${FRC_INITIAL_JOB:-} ]]; then
    options+=(--initial-job "$FRC_INITIAL_JOB")
fi
run_python "$root/v5/prepare.py" --cells "$cells" --build "$root/build" --out "$run_dir" "${options[@]}"
cd "$run_dir"
module list > modules.txt 2>&1
mpirun --version > mpi.txt
ldd "$binary" > libraries.txt
if grep -F 'not found' libraries.txt; then exit 3; fi
if [[ -n ${FRC_INITIAL_JOB:-} ]]; then
    initial_dir="$root/runs/job-$FRC_INITIAL_JOB/initial"
    echo "Reading the same initial state as job $FRC_INITIAL_JOB at $(date -Is)"
else
    echo "Preparing Hill initial state at $(date -Is)"
    initial_dir="$run_dir/initial"
    run_python "$root/v5/initial.py" --cells "$cells" --out "$initial_dir"
fi
test "$(cat "$initial_dir/ready.txt")" = "$cells"
cp "$initial_dir/loading.json" loading.json

echo "Starting WarpX on eight DCUs at $(date -Is)"
LOW_E_FRC_INIT="$initial_dir" mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$binary" inputs > warpx.log 2>&1 || {
    tail -60 warpx.log
    exit 1
}
run_python "$root/v5/prepare.py" --finish "$run_dir"
if [[ $cells == 112 ]]; then
    cpu_root="$HOME/low_e_frc/linux_v4"
    reference=${FRC_LINUX_V4_RUN:-}
    if [[ -z $reference && -s $cpu_root/submission.id ]]; then
        job=$(cut -d';' -f1 "$cpu_root/submission.id")
        if [[ $job =~ ^[0-9]+$ && -s $cpu_root/runs/job-$job/results/summary.json ]]; then
            reference="$cpu_root/runs/job-$job/run"
        fi
    fi
    args=()
    if [[ -n $reference ]]; then args+=(--linux-run "$reference"); fi
    run_python "$root/v5/verify.py" --run "$run_dir" --out "$run_dir/results" "${args[@]}" > compare.log
else
    run_python "$root/v5/grid_report.py" --run "$run_dir"
fi
echo "Finished at $(date -Is), results in $run_dir"

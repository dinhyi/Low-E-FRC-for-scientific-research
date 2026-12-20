#!/bin/bash
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --output=experiments/20_v6_periodic_e15_lifetime_8us/slurm-%j.out
#SBATCH --error=experiments/20_v6_periodic_e15_lifetime_8us/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$PWD
e=$PWD/experiments/20_v6_periodic_e15_lifetime_8us
a=$PWD/experiments/19_v6_periodic_e15_tsc_4us
test -f "$a/build19/READY"
sha256sum -c "$a/before"
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
test "$(df -PB1 .|awk 'END{print $4}')" -gt 3000000000
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 18000000000
job=$e/job-$SLURM_JOB_ID
mkdir "$job"
sha256sum "$a/build19/exp19" > "$job/binary"
cmp "$job/binary" "$a/job-1479080/binary"
work=$(mktemp -d "/dev/shm/frc20-$SLURM_JOB_ID-XXXXXXXX")
trap 'py -c "import shutil,sys,pathlib; p=pathlib.Path(sys.argv[1]).resolve(); assert p.parent==pathlib.Path(\"/dev/shm\") and p.name.startswith(\"frc20-\"+sys.argv[2]+\"-\"); shutil.rmtree(p)" "$work" "$SLURM_JOB_ID"' EXIT
export LOW_E_FRC19_INIT=$work/initial
date -Is
py "$a/scripts/start.py" "$LOW_E_FRC19_INIT"
cp "$LOW_E_FRC19_INIT/loading.json" "$job/"
py -c 'import json,sys; a,b=[json.load(open(p+"/loading.json")) for p in sys.argv[1:]];assert a["blocks"]==b["blocks"] and len(a["blocks"])==8;print("8 blocks matched")' "$job" "$a/job-1479080"
cd "$job"
sed -e 's/^max_step = 8000$/max_step = 16000/' -e 's/^snapshots.intervals = .*/snapshots.intervals = 8000:16000:2000/' "$a/job-1479080/8000/inputs" > inputs
cmp inputs "$e/scripts/inputs"
date -Is
mpirun -n 8 -x LOW_E_FRC19_INIT bash "$root/v5/rank.sh" "$a/build19/exp19" inputs > warpx.log 2>&1 || { tail -30 warpx.log; exit 1; }
date -Is
py "$e/scripts/check.py"

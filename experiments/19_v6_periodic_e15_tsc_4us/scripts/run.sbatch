#!/bin/bash
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --output=experiments/19_v6_periodic_e15_tsc_4us/slurm-%j.out
#SBATCH --error=experiments/19_v6_periodic_e15_tsc_4us/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$PWD
e=$PWD/experiments/19_v6_periodic_e15_tsc_4us
test -f "$e/build19/READY"
sha256sum -c "$e/before"
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
test "$(df -PB1 .|awk 'END{print $4}')" -gt 3500000000
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 18000000000
job=$e/job-$SLURM_JOB_ID
mkdir "$job"
sha256sum "$e/build19/exp19" > "$job/binary"
case "$1" in
gate) steps="0 800";;
long) steps=8000; prior=$e/job-$2
cmp "$job/binary" "$prior/binary"
py -c 'import json,sys; assert all(json.load(open(sys.argv[1]+"/"+k+"/verdict.json"))["passed"] for k in ("0","800"))' "$prior";;
*) exit 2;;
esac
work=$(mktemp -d "/dev/shm/frc19-$SLURM_JOB_ID-XXXXXXXX")
trap 'py -c "import shutil,sys,pathlib; p=pathlib.Path(sys.argv[1]).resolve(); assert p.parent==pathlib.Path(\"/dev/shm\") and p.name.startswith(\"frc19-\"+sys.argv[2]+\"-\"); shutil.rmtree(p)" "$work" "$SLURM_JOB_ID"' EXIT
export LOW_E_FRC19_INIT=$work/initial
date -Is
py "$e/scripts/start.py" "$LOW_E_FRC19_INIT"
cp "$LOW_E_FRC19_INIT/loading.json" "$job/"
if [[ $1 == long ]];then
 py -c 'import json,sys; a,b=[json.load(open(p+"/loading.json")) for p in sys.argv[1:]];assert a["blocks"]==b["blocks"]' "$job" "$prior"
fi
for n in $steps;do
 mkdir "$job/$n"
 cd "$job/$n"
 sed "s/^max_step = 8000/max_step = $n/" "$e/scripts/inputs" > inputs
 if [[ $n == 8000 ]];then sed -i "s/^rho_bounds.intervals = 20$/rho_bounds.intervals = 1/" inputs; fi
 if [[ $n != 8000 ]];then
   mkdir "$work/fields$n"
   ln -s "$work/fields$n" fields
 fi
 date -Is
 mpirun -n 8 -x LOW_E_FRC19_INIT bash "$root/v5/rank.sh" "$e/build19/exp19" inputs > warpx.log 2>&1 || { tail -30 warpx.log; exit 1; }
 py "$e/scripts/validate.py" "$n"
 if [[ $n != 8000 && -L fields ]];then unlink fields;fi
 date -Is
done

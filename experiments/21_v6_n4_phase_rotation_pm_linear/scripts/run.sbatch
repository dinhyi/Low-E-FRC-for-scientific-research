#!/bin/bash
#SBATCH -p hx1hdnormal01
#SBATCH -N 1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
set -eo pipefail
umask 077
root=$SLURM_SUBMIT_DIR
cd "$root"
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
e=$root/experiments/21_v6_n4_phase_rotation_pm_linear
s=$e/scripts
test -f "$e/build21/READY"
df -PB1 "$HOME" /dev/shm
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 14000000000
test "$(df -PB1 "$HOME"|awk 'END{print $4}')" -gt 700000000
t=$(mktemp -d "/dev/shm/e21-$SLURM_JOB_ID-XXXXXXXX")
export LOW_E_FRC_INIT=$t/init TMPDIR=$t
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
py "$root/experiments/03_v5_tsc_4us/scripts/tsc.py" generate "$LOW_E_FRC_INIT"
d=$e/job-$SLURM_JOB_ID
mkdir "$d"
cp "$LOW_E_FRC_INIT/"{loading,validation}.json "$d"
if [[ $1 == gate ]];then steps=0;cases="0 1 3";else
 steps=4800;cases=$1
 test -f "$e/gate.pass"
fi
for c in $cases;do
 echo "C$c $(date -Is)"
 mkdir "$t/C$c" "$d/C$c"
 cd "$t/C$c"
 py "$s/gate.py" start "$c" "$steps"
 cp inputs "$d/C$c/"
 mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$e/build21/exp21" inputs > "$d/C$c/warpx.log" 2>&1 || { tail -40 "$d/C$c/warpx.log"; exit 1; }
 ln -s "$d/C$c/warpx.log" warpx.log
 py "$s/gate.py" audit "$c"
 cp audit.json "$d/C$c"
 cp mid/step000000/Header "$d/C$c/mid_header"
 cp -r diags/reducedfiles "$d/C$c/"
 if [[ $steps == 4800 ]];then py "$s/reduce.py" "$d/C$c";fi
done
cd "$d"
if [[ $steps == 0 ]];then
 py -c 'import json; a,b=[json.load(open("C%d/audit.json"%i)) for i in (1,3)]; assert abs(a["K"]/b["K"]-1)<.001'
fi
touch DONE
py -c 'import os,sys,shutil,pathlib;p=pathlib.Path(sys.argv[1]).resolve();assert p.parent==pathlib.Path("/dev/shm") and p.name.startswith("e21-"+os.environ["SLURM_JOB_ID"]+"-") and p.owner()==os.environ["USER"];shutil.rmtree(p)' "$t"

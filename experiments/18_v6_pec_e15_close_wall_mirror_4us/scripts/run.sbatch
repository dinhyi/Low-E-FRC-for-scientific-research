#!/bin/bash
#SBATCH --partition=hx1hdnormal01
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --cpus-per-task=16
#SBATCH --gres=dcu:8
#SBATCH --output=experiments/18_v6_pec_e15_close_wall_mirror_4us/slurm-%j.out
#SBATCH --error=experiments/18_v6_pec_e15_close_wall_mirror_4us/slurm-%j.err
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
root=$PWD
e=$PWD/experiments/18_v6_pec_e15_close_wall_mirror_4us
p=$PWD/experiments/14_v6_pec_e15_smoke
source v5/env.sh
set -u
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "7c79a194a496cfc2307c2fee2a0feff53fe1abc4822eb0fd15536a72ef897f61  $p/build/pec14" | sha256sum -c -
mode=$1
case "$mode" in
gate) steps=800; interval="0:800:20"; vars="rho Ex Ey Ez Bx By Bz";;
long) test -s "$e/pass.json"; steps=8000; interval="0:0:1,3200:8000:1600";vars="rho Ex Ey Ez Bx By Bz T_proton divB";;
*) exit 1;;
esac
test "$(df -PB1 .|awk 'END{print $4}')" -gt 4000000000
test "$(df -PB1 /dev/shm|awk 'END{print $4}')" -gt 38000000000
dir=$e/job-$SLURM_JOB_ID
mkdir "$dir"
work=$(mktemp -d "/dev/shm/pec18-$SLURM_JOB_ID-XXXXXXXX")
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME PYTHONNOUSERSITE=1 "$HOME/low_e_frc/linux_v4/env/bin/python" -Bu "$@"; }
cleanup(){
 if [[ "$work" == /dev/shm/pec18-"$SLURM_JOB_ID"-???????? && -O "$work" ]];then
    py -c 'import sys,shutil;shutil.rmtree(sys.argv[1])' "$work"
 fi
}
trap cleanup EXIT
export LOW_E_FRC_INIT="$work/init"
date -Is
py "$e/scripts/load14.py" "$LOW_E_FRC_INIT"
cp "$work/init/stats.json" "$dir/"
grep -qx "eb2.cylinder_radius = 0.460" "$e/scripts/inputs"
cd "$work"
if [[ $mode == gate ]];then
 mkdir zero
 (cd zero
 sed "s/^snapshots.fields_to_plot =.*/snapshots.fields_to_plot = rho Bz/" "$e/scripts/inputs" > inputs
 mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$p/build/pec14" inputs > "$dir/zero.log" 2>&1
 py "$e/scripts/native.py" "$root" "$dir" 0)
fi
sed -e "s/^max_step = 0$/max_step = $steps/" -e "s/^snapshots.intervals =.*/snapshots.intervals = $interval/" -e "s/^snapshots.fields_to_plot =.*/snapshots.fields_to_plot = $vars/" "$e/scripts/inputs" > inputs
grep -qx "max_step = $steps" inputs
cp inputs "$dir/"
ln -s "$dir/diags" diags
mkdir "$dir/diags"
if [[ $mode == gate ]];then
 cat >> inputs <<EOF
density18.diag_type = Full
density18.format = plotfile
density18.file_prefix = density/step
density18.intervals = 1
density18.write_species = 0
density18.fields_to_plot = rho
EOF
 sed -i 's/^diagnostics.diags_names = snapshots$/diagnostics.diags_names = snapshots density18/' inputs
 cp inputs "$dir/"
fi
if [[ $mode == long ]];then
 mkdir "$dir/fields"
 ln -s "$dir/fields" fields
 cat >> inputs <<EOF
diagnostic15.diag_type = Full
diagnostic15.format = plotfile
diagnostic15.file_prefix = monitor/step
diagnostic15.intervals = 0:8000:100
diagnostic15.write_species = 0
diagnostic15.fields_to_plot = rho Ex Ey Ez
EOF
 sed -i 's/^diagnostics.diags_names = snapshots$/diagnostics.diags_names = snapshots diagnostic15/' inputs
 cp inputs "$dir/"
fi
date -Is
set +e
mpirun -n 8 -x LOW_E_FRC_INIT bash "$root/v5/rank.sh" "$p/build/pec14" inputs > "$dir/warpx.log" 2>&1
rc=$?
set -e
echo "$rc" > "$dir/exit"
date -Is
cp device.* "$dir/"
if [[ $mode == gate ]];then
 mkdir "$dir/fields"
 for f in fields/step000000 fields/step000200 fields/step000400 fields/step000600 fields/step000800; do if [[ -d "$f" ]];then cp -r "$f" "$dir/fields/"; fi; done
fi
py "$e/scripts/native.py" "$root" "$dir" 10
py "$e/scripts/wall.py" "$root" "$dir" "$mode"
date -Is
exit "$rc"

#!/bin/bash
set -eo pipefail
umask 077
root=$PWD
source v5/env.sh
set -u
e=$root/experiments/21_v6_n4_phase_rotation_pm_linear
s=$root/source/warpx-26.11/Source
f=$root/experiments/02_v5_peripheral_hyper_resistivity_4us/build
sha256sum build/bin/warpx.3d experiments/02*/build/bin/warpx.3d experiments/14*/build/pec14 > "$e/before"
cd "$e/build21"
test ! -e exp21
mkdir -p tmp
export TMPDIR=$PWD/tmp
cp "$s/Initialization/"{WarpXInitData.cpp,LowEFRC.H} .
cp "$f/HybridPICSolveE.cpp" .
cp ../scripts/drift.h .
patch --batch --fuzz=0 LowEFRC.H < ../scripts/loader.patch
python3 -B ../scripts/link.py "$root/build" "$s"
ldd exp21 > dependencies.txt
if grep 'not found' dependencies.txt; then exit 1;fi
grep -aqF 'FRC21 initialized' exp21
cd "$root"
sha256sum -c "$e/before"
sha256sum "$e/build21/exp21"
touch "$e/build21/READY"

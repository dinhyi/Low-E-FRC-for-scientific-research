#!/bin/bash
set -eo pipefail
umask 077
root=$PWD
source v5/env.sh
set -u
e=$root/experiments/19_v6_periodic_e15_tsc_4us
s=$root/source/warpx-26.11/Source
f=$root/experiments/02_v5_peripheral_hyper_resistivity_4us/build
sha256sum build/bin/warpx.3d experiments/02*/build/bin/warpx.3d experiments/14*/build/pec14 > "$e/before"
cd "$e/build19"
test ! -e exp19
mkdir -p tmp
export TMPDIR=$PWD/tmp
cp "$s/Initialization/"{WarpXInitData.cpp,LowEFRC.H} .
cp "$f/HybridPICSolveE.cpp" .
patch --batch --fuzz=0 HybridPICSolveE.cpp < ../scripts/ellipsoid.patch
patch --batch --fuzz=0 LowEFRC.H < ../scripts/loader.patch
python3 -B ../scripts/link.py "$root/build" "$s"
ldd exp19 > dependencies.txt
if grep 'not found' dependencies.txt; then exit 1;fi
grep -aqF 'FRC19 initialized' exp19
cd "$root"
sha256sum -c "$e/before"
sha256sum "$e/build19/exp19"
touch "$e/build19/READY"

#!/usr/bin/env bash
set -eo pipefail
umask 077
source v5/env.sh
mkdir -p v7/build
export TMPDIR=/tmp
sha256sum build/bin/warpx.3d experiments/14_v6_pec_e15_smoke/build/pec14 source/warpx-26.11/Source/Initialization/LowEFRC.H > v7/build/reference.sha
python3 -Bu v7/hpc/compile_pec7.py
sha256sum -c v7/build/reference.sha
sha256sum v7/build/pec7 | tee v7/build/pec7.sha256
touch v7/build/READY

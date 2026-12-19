#!/bin/bash
set -eo pipefail
umask 077
e=experiments/14_v6_pec_e15_smoke
source v5/env.sh
export TMPDIR=$PWD/$e/build
sha256sum build/bin/warpx.3d experiments/02*/build/bin/warpx.3d source/warpx-26.11/Source/Initialization/LowEFRC.H > "$e/build/reference.sha"
python3 -Bu "$e/scripts/compile14.py"
sha256sum -c "$e/build/reference.sha"
sha256sum "$e/build/pec14"
touch "$e/build/READY"

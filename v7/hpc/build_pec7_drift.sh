#!/usr/bin/env bash
# From the project root, run bash v7/hpc/build_pec7_drift.sh on the WarpX host.
set -eo pipefail
umask 077
source v5/env.sh
set -u
mkdir -p v7/build_drift v7/build
run=$(mktemp -d v7/build_drift/pec7_drift.XXXXXXXX)
export TMPDIR="$PWD/$run"
echo "PEC7_DRIFT_V1 build records: $run"

protected=(
    build/bin/warpx.3d
    experiments/14_v6_pec_e15_smoke/build/pec14
    v7/build/pec7
    build/lib/libwarpx.*.a
    source/warpx-26.11/Source/Initialization/LowEFRC.H
    experiments/14_v6_pec_e15_smoke/scripts/PEC14.H
    experiments/14_v6_pec_e15_smoke/scripts/Snapshot14.H
    v7/hpc/PEC7.H
)
sha256sum "${protected[@]}" > "$run/before.sha256"
sha256sum v7/hpc/{PEC7_DRIFT.H,compile_pec7_drift.py,build_pec7_drift.sh} \
    source/warpx-26.11/Source/{Initialization/WarpXInitData.cpp,Evolve/WarpXEvolve.cpp} \
    build/CMakeFiles/{lib_3d.dir/flags.make,app_3d.dir/link.txt} > "$run/sources.sha256"

# Check the originals even on compiler or linker failure. Publish only after verification.
status=0
python3 -Bu v7/hpc/compile_pec7_drift.py "$run" || status=$?
sha256sum "${protected[@]}" > "$run/after.sha256"
cmp "$run/before.sha256" "$run/after.sha256"
sha256sum -c "$run/sources.sha256"
if (( status != 0 )); then exit "$status"; fi
test -x "$run/pec7_drift"
grep -aqF 'PEC7_DRIFT initialized:' "$run/pec7_drift"

sha256sum "$run/pec7_drift" | awk '{print $1 "  v7/build/pec7_drift"}' > "$run/pec7_drift.sha256"
mv -T "$run/pec7_drift" v7/build/pec7_drift
mv -T "$run/pec7_drift.sha256" v7/build/pec7_drift.sha256
sha256sum -c v7/build/pec7_drift.sha256
echo "PEC7_DRIFT_V1 ready"

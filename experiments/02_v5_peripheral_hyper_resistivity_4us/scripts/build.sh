#!/usr/bin/env bash
# From the cluster V5 project root. Rebuild the modified object only.
set -eo pipefail
umask 077
root=$(pwd -P)
here=$(cd "$(dirname "$0")/.." && pwd -P)
test "$root" = "$HOME/low_e_frc/v5"
source "$root/v5/env.sh"
set -u
out="$here/build"
mkdir "$out"
mkdir "$out/bin" "$out/tmp"
export TMPDIR="$out/tmp"
src="$root/source/warpx-26.11/Source/FieldSolver/FiniteDifferenceSolver"
old="$root/build"
stat -Lc '%i %s %Y' "$old/bin/warpx.3d" > "$out/original.stat"
cd "$out"
cp "$src/HybridPICSolveE.cpp" .
patch --batch --fuzz=0 HybridPICSolveE.cpp < "$here/scripts/peripheral.patch"
python3 -B "$here/scripts/relink.py" "$old" "$src"
stat -Lc '%i %s %Y' "$old/bin/warpx.3d" | cmp "$out/original.stat" -
grep -aqF 'Low-E FRC initialized: cells=' bin/warpx.3d
ldd bin/warpx.3d > dependencies.txt
if grep 'not found' dependencies.txt; then exit 4; fi
stat -c '%n %s' bin/warpx.3d
echo "V5 original executable unchanged. Experiment binary ready."
touch READY

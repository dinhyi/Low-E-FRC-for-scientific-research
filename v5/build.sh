#!/usr/bin/env bash
# Run from a separate V5 project root containing v1/...v5/. No changes under ~/software.
set -eo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
root=$(dirname "$here")
cd "$root"
source "$here/env.sh"
set -u
umask 077
test "$root" = "$HOME/low_e_frc/v5"
source_dir="$root/source/warpx-26.11"
build_dir="$root/build"
test ! -L "$root/source" && test ! -L "$build_dir" || exit 2
if [[ ! -e "$source_dir" ]]; then
    mkdir -p "$root/source"
    tar -xzf "$HOME/software/warpx-26.11.tar.gz" -C "$root/source"
fi
test -d "$HOME/software/amrex-26.11"
python3 "$here/integrate.py" "$source_dir"
/usr/bin/cmake -S "$source_dir" -B "$build_dir" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER="$(command -v gcc)" \
    -DCMAKE_CXX_COMPILER="$(command -v hipcc)" -DCMAKE_CXX_FLAGS="--offload-arch=gfx938" \
    -DAMReX_AMD_ARCH=gfx936 -DWarpX_amrex_src="$HOME/software/amrex-26.11" \
    -DFETCHCONTENT_FULLY_DISCONNECTED=ON -DBUILD_TESTING=OFF \
    -DWarpX_DIMS=3 -DWarpX_COMPUTE=HIP -DWarpX_MPI=ON -DWarpX_EB=ON \
    -DWarpX_PRECISION=DOUBLE -DWarpX_PARTICLE_PRECISION=DOUBLE \
    -DWarpX_OPENPMD=OFF -DWarpX_FFT=OFF -DWarpX_QED=OFF -DWarpX_PYTHON=OFF \
    -DWarpX_ASCENT=OFF -DWarpX_CATALYST=OFF -DWarpX_APP=ON
/usr/bin/cmake --build "$build_dir" --parallel "${BUILD_JOBS:-8}"
test -x "$build_dir/bin/warpx.3d"
grep -aqF 'Low-E FRC initialized: cells=' "$build_dir/bin/warpx.3d"

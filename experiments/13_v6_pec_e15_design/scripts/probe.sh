set -eu
date -Is; df -PB1 "$HOME"; df -Pi "$HOME"
h=experiments/02_v5_peripheral_hyper_resistivity_4us/build
grep -E '^(WarpX_(DIMS|COMPUTE|EB|MPI|PRECISION|PARTICLE_PRECISION)|AMReX_AMD_ARCH|CMAKE_PROJECT_VERSION):' build/CMakeCache.txt
stat -c '%n %s %Y' "$h/bin/warpx.3d"
sha256sum "$h/bin/warpx.3d" "$h/HybridPICSolveE.cpp"
grep -aFo 'expected a periodic box from -0.8 to 0.8 m matching ready.txt' "$h/bin/warpx.3d" | head -1
grep -nE 'peripheral|hybrid_hyper|solve_for_Faraday|Apply.*Boundary' "$h/HybridPICSolveE.cpp" | head -22
cd source/warpx-26.11/Source
find . -name 'LowEFRC.H' -o -name 'HybridPICModel.cpp' -o -name 'WarpX_PEC.cpp' -o -name 'WarpXPushFieldsHybridPIC.cpp' -o -name 'HybridPICSolveE.cpp' -o -name 'WarpX.cpp' -o -name 'WarpXInitData.cpp' | sort | xargs sha256sum
grep -nE 'LowEFRC|low_e_frc|isPeriodic|ready.txt' $(find . -name 'LowEFRC.H' -o -name 'WarpXInitData.cpp') | head -18

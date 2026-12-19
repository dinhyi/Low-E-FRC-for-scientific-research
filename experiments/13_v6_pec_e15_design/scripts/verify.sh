set -eu
h=experiments/02_v5_peripheral_hyper_resistivity_4us/build
sed -n '35,52p;1331,1347p' "$h/HybridPICSolveE.cpp"
cd source/warpx-26.11/Source
sed -n '287,310p;914,931p' Initialization/WarpXInitData.cpp
sed -n '142,191p' FieldSolver/FiniteDifferenceSolver/EvolveB.cpp
sed -n '46,68p' $(find . -name LowEFRC.H)
grep -n -E 'EB|pec|PEC|Boundary' FieldSolver/WarpXPushFieldsHybridPIC.cpp | head -25
grep -n -E 'use_eb|EB::enabled|Scrape' Particles/MultiParticleContainer.cpp | head -16
date -Is; df -PB1 "$HOME"

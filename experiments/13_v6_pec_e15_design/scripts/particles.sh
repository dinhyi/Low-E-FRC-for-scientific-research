set -eu
cd source/warpx-26.11/Source
sed -n '925,945p;1259,1272p' Initialization/WarpXInitData.cpp
sed -n '322,334p;828,836p' Evolve/WarpXEvolve.cpp 2>/dev/null || sed -n '322,334p;828,836p' $(find . -name WarpXEvolve.cpp)
sed -n '1241,1289p' Particles/MultiParticleContainer.cpp
sed -n '928,949p' Particles/WarpXParticleContainer.cpp
sed -n '715,737p;922,932p' BoundaryConditions/WarpX_PEC.cpp
sed -n '44,53p;782,795p' FieldSolver/FiniteDifferenceSolver/HybridPICModel/HybridPICModel.cpp
grep -n 'ApplyBfieldBoundary' FieldSolver/WarpXPushFieldsEM.cpp | head
grep -n 'Derivative\|Dxx\|Upward' FieldSolver/FiniteDifferenceSolver/EvolveB.cpp | head -6
sha256sum $(find . -name LowEFRC.H)
date -Is; df -PB1 "$HOME"

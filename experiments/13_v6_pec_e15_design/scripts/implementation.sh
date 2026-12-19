set -eu
cd source/warpx-26.11/Source
sed -n '18,49p' EmbeddedBoundary/Enabled.cpp
sed -n '978,1005p;1254,1273p' Initialization/WarpXInitData.cpp
grep -nEi 'update|skip' FieldSolver/FiniteDifferenceSolver/EvolveB.cpp | head -10
grep -nE 'Direct|doDepositionShapeN<2>|doChargeDepositionShapeN<2>|doDirect.*<2>' Particles/WarpXParticleContainer.cpp | head -15
grep -nE 'Apply.*Boundary|Apply.*PEC' BoundaryConditions/WarpXFieldBoundaries.cpp | head -24
grep -nE 'set to zero|equal to zero|set.*0\.|= 0\._rt' BoundaryConditions/WarpX_PEC.cpp | head -14
grep -inE 'hybrid|embedded' Initialization/WarpXInitData.cpp | head -16
grep -inE 'eb|boundary' FieldSolver/FiniteDifferenceSolver/HybridPICModel/HybridPICModel.cpp | grep -E 'assert|abort|Apply' | head -15

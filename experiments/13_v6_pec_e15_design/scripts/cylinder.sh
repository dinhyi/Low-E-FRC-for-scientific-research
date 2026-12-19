set -eu
grep -in 'cylinder' "$HOME"/software/amrex-26.11/Src/EB/AMReX_EB2.cpp | head -18
cd source/warpx-26.11/Source
sed -n '1647,1666p;1687,1692p' Initialization/WarpXInitData.cpp
grep -rinE 'reduce_particle_shape|ReduceParticleShape|MarkReducedShapeCells' Particles EmbeddedBoundary | head -22
grep -nEi 'eb_enabled|EB::enabled|hybrid' FieldSolver/WarpXPushFieldsEM.cpp | head -15
sed -n '2973,2996p' FieldSolver/FiniteDifferenceSolver/HybridPICModel/HybridPICModel.cpp
grep -nE 'Apply.*Boundary|Apply.*BC' FieldSolver/WarpXPushFieldsHybridPIC.cpp
grep -nEi 'eb|update' FieldSolver/FiniteDifferenceSolver/EvolveB.cpp | head -10

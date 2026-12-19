set -eu
cd source/warpx-26.11/Source
grep -nrE '"eb_enabled"|eb2.*geom_type|bool enabled *\(' EmbeddedBoundary WarpX.cpp Initialization | head -18
sed -n '1257,1265p;1336,1343p' FieldSolver/FiniteDifferenceSolver/HybridPICSolveE.cpp
grep -nE 'B_ext_grid_type|B_external_grid|B_external' Initialization/WarpXInitData.cpp | head -18
grep -nE 'if.*\(.*[Hh]ybrid|current_deposition_algo' WarpX.cpp | grep -i -E 'hybrid|current_deposition_algo =' | head -20
grep -n 'UpdateB\|UpdateE\|StairCase' EmbeddedBoundary/EmbeddedBoundaryInit.cpp | head -10
grep -n 'isPeriodic\|constexpr\|field\|FRC_INIT' $(find . -name LowEFRC.H) | head -22
df -PB1 "$HOME"; date -Is

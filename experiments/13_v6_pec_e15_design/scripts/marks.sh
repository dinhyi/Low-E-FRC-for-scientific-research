set -eu
echo "$PWD"
grep -iE 'amrex.*(src|source_dir|/amrex|repo)' build/CMakeCache.txt | head -10
grep -nE 'mark|hybrid|Shape|algo|else' source/warpx-26.11/Source/Initialization/WarpXInitData.cpp | awk -F: '$1>1610 && $1<1700'
find build source -iname 'AMReX_EB2*' | head -10
find source -name ExternalField.cpp -o -name 'ParticleScraper.H' | xargs sha256sum
grep -nE 'update|flag|[Hh]ybrid|EB' source/warpx-26.11/Source/FieldSolver/FiniteDifferenceSolver/EvolveB.cpp | head -28

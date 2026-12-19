set -eu
cd source/warpx-26.11/Source
grep -rinE 'reduce_particle_shape|eb_update_B|markcellstoupdate' --include='*.cpp' . | grep -E 'Hybrid|WarpXInit|WarpX.cpp|EvolveB|ParticleContainer|EmbeddedBoundary' | head -28
sed -n '72,91p' $(find . -name ExternalField.cpp)
grep -rinE 'eb_enabled|EB::enabled' --include='*.cpp' . | grep -E 'Hybrid|InitData' | head -22
cd ../../../..
find . -name AMReX_EB2.cpp -print | head -2 | while read -r f; do grep -nE 'cylinder|Cylinder' "$f" | head -15; done

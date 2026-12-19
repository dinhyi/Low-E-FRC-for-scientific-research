set -eu
h=experiments/02_v5_peripheral_hyper_resistivity_4us/build
LC_ALL=C grep -aFo -e 'cylinder_has_fluid_inside' -e 'cylinder_direction' -e 'cylinder_radius' -e 'boundary.particle_eb' -e 'expected a periodic box from -0.8 to 0.8 m matching ready.txt' "$h/bin/warpx.3d" | sort -u
sed -n '145,166p' "$HOME/software/amrex-26.11/Src/EB/AMReX_EB2.cpp"
cd source/warpx-26.11/Source
sed -n '158,205p' EmbeddedBoundary/EmbeddedBoundaryInit.cpp
grep -nE 'doChargeDeposition|DepositCharge|ChargeDeposition' Particles/WarpXParticleContainer.cpp | head -12
grep -n 'CheckGridding\|Apply.*PEC\|PEC::' BoundaryConditions/WarpXFieldBoundaries.cpp | head -25
df -PB1 "$HOME";date -Is

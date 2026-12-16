#!/usr/bin/env bash
# Source before enabling nounset. The site modules assume unset variables are harmless.
if ! type module >/dev/null 2>&1; then source /etc/profile || return 2; fi
module purge || return 2
module load anaconda3/2023.09 || return 2
module load compiler/dtk/26.04 compiler/gcc/12.2.0 mpi/openmpi/4.1.8/gcc-12.2.0/shca || return 2
unset OMPI_MCA_mca_base_component_path
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}$HOME/software/lib"
export LC_ALL=C OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1

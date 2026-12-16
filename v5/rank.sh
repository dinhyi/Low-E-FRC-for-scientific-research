#!/usr/bin/env bash
# One Open MPI rank per DCU, on a single node reserved in full.
set -euo pipefail
rank=${OMPI_COMM_WORLD_LOCAL_RANK:?Missing Open MPI local rank}
[[ ${OMPI_COMM_WORLD_SIZE:-0} == 8 && ${OMPI_COMM_WORLD_LOCAL_SIZE:-0} == 8 && $rank =~ ^[0-7]$ ]] || exit 21
mask=${ROCR_VISIBLE_DEVICES:-${HIP_VISIBLE_DEVICES:-${CUDA_VISIBLE_DEVICES:-}}}
if [[ -n $mask ]]; then
    IFS=, read -ra ids <<<"$mask"
    [[ ${#ids[@]} == 8 && $mask != *, ]] || { echo "Unexpected DCU mask $mask" >&2; exit 22; }
    seen=,
    for id in "${ids[@]}"; do
        [[ -n $id && $id != *[[:space:]]* && $seen != *",$id,"* ]] || exit 22
        seen+="$id,"
    done
    dev=${ids[$rank]}
else
    dev=$rank
fi
if [[ -n ${ROCR_VISIBLE_DEVICES:-} ]]; then
    export ROCR_VISIBLE_DEVICES=$dev
    unset HIP_VISIBLE_DEVICES CUDA_VISIBLE_DEVICES
else
    export HIP_VISIBLE_DEVICES=$dev
    unset ROCR_VISIBLE_DEVICES CUDA_VISIBLE_DEVICES
fi
printf '%s\n' "$dev" > "device.$rank.txt"
exec "$@"

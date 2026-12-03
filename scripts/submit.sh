#!/bin/bash
# Submit production tasks as slurm arrays.
#
# usage: scripts/submit.sh                 all tasks 1..N (N from N_GEN_TOTAL / EVENTS_PER_JOB)
#        scripts/submit.sh <first> <last>  a range, e.g. 1 2400 for the closure tranche
#        scripts/submit.sh --list <file>   task ids from a file (written by status.py --missing)
#
# Each array element runs TASKS_PER_JOB consecutive tasks (see bundle.sh), so a range is
# rounded outwards to whole bundles. Finished tasks exit immediately, so that rounding and
# resubmitting a range are both safe. One sbatch call holds at most ARRAY_CHUNK elements.
# Add DRYRUN=1 to print the sbatch commands without submitting.
set -euo pipefail
source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"
mkdir -p "${WORK}/logs" "${OUTDIR}/raw"
K="${TASKS_PER_JOB:-1}"

SBATCH=(sbatch --parsable --job-name=ttgen
        --nodes=1 --ntasks=1 --cpus-per-task="${CORES_PER_JOB}" --mem-per-cpu="${MEM_PER_CPU}"
        --time="${WALLTIME}" --output="${WORK}/logs/%A_%a.out")
# Account and partition are passed only if set: some clusters require them, others
# choose a default account and route jobs by their time limit.
if [[ -n "${SLURM_ACCOUNT}" ]]; then SBATCH+=(--account="${SLURM_ACCOUNT}"); fi
if [[ -n "${SLURM_PARTITION}" ]]; then SBATCH+=(--partition="${SLURM_PARTITION}"); fi
run() { if [[ -n "${DRYRUN:-}" ]]; then echo "$*"; else "$@"; fi; }
# usage: submit_array <array spec> <offset in elements>
submit_array() {
    run "${SBATCH[@]}" --array="$1%${ARRAY_THROTTLE}" \
        --export="ALL,TTGEN_ROOT=${TTGEN_ROOT},OFFSET=$2,TASKS_PER_JOB=${K}" "${TTGEN_ROOT}/scripts/bundle.sh"
}

if [[ "${1:-}" == "--list" ]]; then
    # arbitrary task ids -> the bundles holding them, one array per chunk-sized block
    mapfile -t UNITS < <(awk -v k="${K}" '{ print int(($1 - 1) / k) + 1 }' "$2" | sort -n | uniq)
    echo "submit: ${#UNITS[@]} array elements of ${K} task(s) each, from $2"
    declare -A BLOCKS=()
    for u in "${UNITS[@]}"; do
        block=$(( (u - 1) / ARRAY_CHUNK ))
        local_id=$(( u - block * ARRAY_CHUNK ))
        BLOCKS[${block}]="${BLOCKS[${block}]:+${BLOCKS[${block}]},}${local_id}"
    done
    for block in "${!BLOCKS[@]}"; do
        submit_array "${BLOCKS[${block}]}" "$(( block * ARRAY_CHUNK ))"
    done
    exit 0
fi

FIRST="${1:-1}"
LAST="${2:-$(ttgen_njobs)}"
UFIRST=$(( (FIRST - 1) / K + 1 ))
ULAST=$(( (LAST - 1) / K + 1 ))
echo "submit: tasks $(( (UFIRST - 1) * K + 1 ))..$(( ULAST * K )) of $(ttgen_njobs), as $(( ULAST - UFIRST + 1 )) array elements of ${K} task(s), ${EVENTS_PER_JOB} events per task"
block_first=$(( (UFIRST - 1) / ARRAY_CHUNK ))
block_last=$(( (ULAST - 1) / ARRAY_CHUNK ))
for (( block = block_first; block <= block_last; block++ )); do
    offset=$(( block * ARRAY_CHUNK ))
    lo=$(( UFIRST > offset + 1 ? UFIRST - offset : 1 ))
    hi=$(( ULAST < offset + ARRAY_CHUNK ? ULAST - offset : ARRAY_CHUNK ))
    submit_array "${lo}-${hi}" "${offset}"
done

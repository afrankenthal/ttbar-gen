#!/bin/bash
# One slurm array element: runs TASKS_PER_JOB consecutive tasks, one after another, by
# calling job.sh for each. Bundling keeps the number of queued jobs under per-user submit
# limits. A failed task does not stop the rest; the element exits non-zero if any failed,
# and status.py --missing lists what to resubmit.
#
# Array element u covers tasks (u-1)*TASKS_PER_JOB + 1 ... u*TASKS_PER_JOB.
set -uo pipefail
ROOT="${TTGEN_ROOT:?bundle.sh is started by submit.sh, which sets TTGEN_ROOT}"
K="${TASKS_PER_JOB:-1}"
source "${ROOT}/config.sh"
UNIT=$(( ${OFFSET:-0} + ${SLURM_ARRAY_TASK_ID:?bundle.sh runs as a slurm array element} ))
FIRST=$(( (UNIT - 1) * K + 1 ))
LAST=$(( UNIT * K ))
NJOBS=$(ttgen_njobs)
if (( LAST > NJOBS )); then LAST=${NJOBS}; fi

failed=0
for (( task = FIRST; task <= LAST; task++ )); do
    if ! bash "${ROOT}/scripts/job.sh" "${task}"; then
        echo "bundle: task ${task} failed" >&2
        failed=$(( failed + 1 ))
    fi
done
echo "bundle: element ${UNIT}, tasks ${FIRST}..${LAST}, ${failed} failed"
exit $(( failed > 0 ))

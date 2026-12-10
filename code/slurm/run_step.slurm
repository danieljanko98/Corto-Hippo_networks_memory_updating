#!/bin/bash
# Generic launcher for one pipeline step. Normally submitted by submit_all.sh:
#   sbatch --array=0-<N-1> run_step.slurm <per-participant step>
#   sbatch                 run_step.slurm <group step>
# The array index selects the participant (row of rawdata/participants.tsv).
# MATLAB always exits 0: failures are recorded by run_step in
# derivatives/pipeline_logs/<step>/, so later steps still run on the
# participants that are fine.

STEP="$1"
CODE_DIR="${CODE_DIR:-/data/projects/mega/code}"
source "${CODE_DIR}/slurm/cluster_settings.sh"

. "${ENV_SCRIPT}"
module load "${MATLAB_MODULE}"

IDX=0
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    IDX=$((SLURM_ARRAY_TASK_ID + 1))
fi

echo "=== ${STEP} | index ${IDX} | job ${SLURM_JOB_ID:-local} | $(date) ==="
matlab -nodisplay -nosplash -r \
  "try, addpath(genpath('${CODE_DIR}')); run_step('${STEP}', ${IDX}); catch e, disp(getReport(e)); end; exit(0)"

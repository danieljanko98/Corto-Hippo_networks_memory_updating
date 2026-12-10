# Cluster-side settings of the MEGA pipeline.
# (Analysis settings - paths, contrasts, ROIs, thresholds - are in
#  config/mega_config.m. PROJECT_ROOT and CODE_DIR must match cfg.root and
#  cfg.code there.)

PROJECT_ROOT="/data/projects/mega"
CODE_DIR="/data/projects/mega/code"
ENV_SCRIPT="/software/current/env.sh"
MATLAB_MODULE="matlab"

# SLURM output (.out/.err) of every job
SLURM_LOG_DIR="${PROJECT_ROOT}/derivatives/pipeline_logs/slurm"

# Resources for every job
CPUS_PER_TASK=4
MEM_PER_CPU="8G"
# Anything else to pass to every sbatch call, e.g. "--partition=normal"
SBATCH_EXTRA=""

# Wall time per step (HH:MM:SS)
declare -A STEP_TIME=(
  [preprocess]=03:00:00          [coregister]=03:00:00
  [smooth]=02:00:00              [segment]=02:00:00
  [subfields]=03:00:00           [trial_info]=01:00:00
  [glm_univariate]=12:00:00      [glm_parametric]=23:00:00
  [normalise_contrasts]=03:00:00 [gm_mask]=05:00:00
  [group_univariate]=10:00:00    [group_parametric]=23:00:00
  [functional_rois]=10:00:00     [cluster_reports]=05:00:00
  [lss_betas]=23:00:00
  [trial_betas_nii]=06:00:00     [lsa_betas]=06:00:00
  [lss_roi_extract]=06:00:00     [mvpa_decode]=23:00:00
  [group_mvpa]=06:00:00          [group_roi_activation]=06:00:00
  [distance_coding]=06:00:00     [connectivity]=23:00:00
  [plots]=12:00:00               [summary]=00:30:00
)

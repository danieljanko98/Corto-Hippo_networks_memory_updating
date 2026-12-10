#!/bin/bash
# Submit the MEGA pipeline to SLURM: every analysis in the Methods, in order,
# each step waiting for the steps it needs.
#
#   bash submit_all.sh                     everything
#   bash submit_all.sh --from STEP         STEP and every step after it
#   bash submit_all.sh --only STEP[,STEP]  just these steps
#   bash submit_all.sh --dry-run ...       print the sbatch calls, submit nothing
#
# Per-participant steps run as job arrays over rawdata/participants.tsv.
# Dependencies use 'afterany': a step starts when the steps it needs have
# finished, whatever happened to individual participants. Participants that
# could not be processed are skipped by later steps and reported in
# derivatives/pipeline_logs/ (pipeline_summary.tsv after the last step).
#
# Settings: slurm/cluster_settings.sh (cluster), config/mega_config.m (analysis).

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/cluster_settings.sh"

# step | S (per participant) or G (group) | steps it waits for
PIPELINE=(
  "preprocess           S"
  "coregister           S preprocess"
  "smooth               S coregister"
  "segment              S coregister"
  "subfields            S coregister"
  "trial_info           S coregister"
  "glm_univariate       S smooth segment"
  "glm_parametric       S smooth"
  "normalise_contrasts  S glm_univariate glm_parametric segment"
  "gm_mask              G segment"
  "group_univariate     G normalise_contrasts gm_mask"
  "group_parametric     G normalise_contrasts gm_mask"
  "functional_rois      G group_univariate segment"
  "cluster_reports      G group_univariate group_parametric"
  "lss_betas            S trial_info segment"
  "trial_betas_nii      S lss_betas"
  "lsa_betas            S trial_info subfields"
  "lss_roi_extract      S lss_betas functional_rois subfields"
  "mvpa_decode          S trial_betas_nii subfields"
  "group_mvpa           G mvpa_decode"
  "group_roi_activation G lsa_betas"
  "distance_coding      G lss_roi_extract"
  "connectivity         G lss_roi_extract"
  "plots                G connectivity distance_coding group_parametric functional_rois"
  "summary              G group_mvpa group_roi_activation distance_coding connectivity plots cluster_reports"
)

FROM=""; ONLY=""; DRY=0
while [ $# -gt 0 ]; do
  case "$1" in
    --from)    FROM="$2"; shift 2 ;;
    --only)    ONLY=",$2,"; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    -h|--help) sed -n '2,17p' "$0"; exit 0 ;;
    *) echo "Unknown option: $1" >&2; exit 1 ;;
  esac
done

if [ "${CODE_DIR}" != "$(dirname "${SCRIPT_DIR}")" ]; then
  echo "WARNING: CODE_DIR in cluster_settings.sh (${CODE_DIR}) is not the folder" >&2
  echo "         this script is in ($(dirname "${SCRIPT_DIR}"))." >&2
fi

PART="${PROJECT_ROOT}/rawdata/participants.tsv"
if [ ! -f "${PART}" ]; then echo "participants.tsv not found: ${PART}" >&2; exit 1; fi
N=$(tail -n +2 "${PART}" | awk 'NF' | wc -l)
if [ "${N}" -lt 1 ]; then echo "No participants in ${PART}" >&2; exit 1; fi
echo "Participants: ${N} (${PART})"
mkdir -p "${SLURM_LOG_DIR}"

declare -A JOB
started=0
[ -z "${FROM}" ] && started=1
known=0
for line in "${PIPELINE[@]}"; do
  read -r step kind deps <<< "${line}"
  [ "${step}" = "${FROM}" ] && started=1 && known=1
  if [ -n "${ONLY}" ]; then
    [[ "${ONLY}" == *",${step},"* ]] || continue
    known=1
  elif [ "${started}" -eq 0 ]; then
    continue
  fi

  depids=()
  for d in ${deps}; do
    [ -n "${JOB[$d]:-}" ] && depids+=("${JOB[$d]}")
  done
  opts=(--parsable --job-name="mega_${step}" --time="${STEP_TIME[$step]:-12:00:00}"
        --cpus-per-task="${CPUS_PER_TASK}" --mem-per-cpu="${MEM_PER_CPU}"
        --export=ALL,CODE_DIR="${CODE_DIR}")
  if [ "${kind}" = "S" ]; then
    opts+=(--array=0-$((N-1)) --output="${SLURM_LOG_DIR}/%x-%A-%a.out" --error="${SLURM_LOG_DIR}/%x-%A-%a.err")
  else
    opts+=(--output="${SLURM_LOG_DIR}/%x-%j.out" --error="${SLURM_LOG_DIR}/%x-%j.err")
  fi
  if [ ${#depids[@]} -gt 0 ]; then
    opts+=(--dependency="afterany:$(IFS=:; echo "${depids[*]}")")
  fi
  # shellcheck disable=SC2206
  extra=(${SBATCH_EXTRA})

  if [ "${DRY}" -eq 1 ]; then
    echo "sbatch ${opts[*]} ${extra[*]} ${SCRIPT_DIR}/run_step.slurm ${step}"
    JOB[$step]="DRY_${step}"
  else
    jid=$(sbatch "${opts[@]}" "${extra[@]}" "${SCRIPT_DIR}/run_step.slurm" "${step}")
    if [ -z "${jid}" ]; then echo "Submission failed at step ${step}" >&2; exit 1; fi
    JOB[$step]="${jid%%;*}"
    printf '%-22s %-2s job %-10s after %s\n' "${step}" "${kind}" "${JOB[$step]}" "${deps:--}"
  fi
done

if [ -n "${FROM}${ONLY}" ] && [ "${known}" -eq 0 ]; then
  echo "No step matched '${FROM}${ONLY}'. Steps:" >&2
  for line in "${PIPELINE[@]}"; do read -r s _ <<< "${line}"; echo "  ${s}" >&2; done
  exit 1
fi
echo "Logs: ${PROJECT_ROOT}/derivatives/pipeline_logs/  (summary: pipeline_summary.tsv)"

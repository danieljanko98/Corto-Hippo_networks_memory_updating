# MEGA analysis code

This folder holds the code for every analysis in the Methods (`../Methods.txt`). It runs end to end from one command, and no script needs editing.
On the cluster this folder lives at `/data/projects/mega/code`.

## Behavioural data: clean it locally first

All analyses read their behavioural information from one cleaned table per participant, `derivatives/trials/<sub>/<sub>_trials.tsv`. Make these tables on your own computer before uploading:

```bash
python3 used_code/Behaviour/clean_behavior.py      # reads MEGA/behavior, writes MEGA/trials
```

- Only the Python standard library is needed. The raw files are never changed.
- Other locations: `--in <behaviour folder> --out <output folder>`; one participant: `--subjects on70`.
- Check `trials/cleaning_summary.tsv` and `trials/cleaning_issues.tsv`.
- Copy the whole output folder to `/data/projects/mega/derivatives/trials/`.
- `trials/trials.json` explains every column.

**Once, before the first rerun on the cluster:** run `compare_trials_with_old_tsv('/data/projects/mega')` in MATLAB.
- It compares the new tables with the old event TSVs and the old swap labels.
- Run it before `trial_info`, because that step overwrites the old `trial_info.mat`.
- The report goes to `derivatives/trials_check/summary.txt`.

## Running it

```bash
cd /data/projects/mega/code/slurm
bash submit_all.sh                    # the whole pipeline
bash submit_all.sh --from connectivity   # one step and everything after it
bash submit_all.sh --only plots,summary  # just these steps
bash submit_all.sh --dry-run          # show the sbatch calls, submit nothing
```

- **Per-participant steps** run as SLURM arrays over every row of `rawdata/participants.tsv`. The array size comes from that file.
- **Group steps** run once.
- **Order:** each step starts once the steps it needs have finished (`afterany`).

To run a single step in MATLAB:

```matlab
addpath(genpath('/data/projects/mega/code'))
run_step('list')                  % steps in order
run_step('glm_univariate', 3)     % participant 3 of participants.tsv
run_step('glm_univariate', 'xq51')
run_step('connectivity')          % group step
```

## Settings: the only files to edit

| File | What it holds |
|---|---|
| `config/mega_config.m` | Project and code paths; SPM and TDT locations; GLM types; ROI sets; contrasts that define functional ROIs; cluster thresholds; connectivity, MVPA and figure options; `overwrite` |
| `slurm/cluster_settings.sh` | Environment script, MATLAB module, CPUs, memory, wall time per step, extra `sbatch` options |
| `config/betaseries_pairs.csv` | Pair list for the connectivity figures in `list` mode |

## Missing data

- **No exclusions.** Every participant in `participants.tsv` is processed.
- **Missing inputs:** if a participant lacks the inputs for a step, that step is skipped for them and the run carries on.
- **Errors:** if a step throws an error, the error is logged and the run carries on. No step stops the pipeline.
- **Where it is reported:**
  - `derivatives/pipeline_logs/<step>/<sub>.tsv`: status (`ok`, `skipped`, `failed`, `partial`) and the reason. The full console output is in `<sub>.log` next to it.
  - `derivatives/pipeline_logs/pipeline_summary.tsv`: all of the above in one table, written by the last step.
  - `subjects.tsv` in each group output folder (each second-level contrast, ROI activation, distance, connectivity, decoding, the GM mask and the functional ROIs): every participant, whether they were included, and why not.

## Steps and Methods sections

| Step | S/G | Methods section | Code |
|---|---|---|---|
| `preprocess` | S | Preprocessing: slice timing, motion estimation, mean functional | `Preprocessing/preprocess_fmri.m` |
| `coregister` | S | Preprocessing: T1w and functionals to the mean functional | `Preprocessing/coregister_to_meanfunc.m` |
| `smooth` | S | Preprocessing: 2 mm FWHM | `Preprocessing/smooth_individual.m` |
| `segment` | S | Preprocessing: six-tissue segmentation, c1–c3, forward deformation | `Preprocessing/segment_t1w.m` (new) |
| `subfields` | S | ROI definition: hippocampal subfields | `ROI_definition/extract_subfields.m`, `coregister_rois_v3.m` |
| `trial_info` | S | Trial list for the single-trial and LS-A models, incl. the baseline / swap / post-swap labels for decoding | `Single_trial_betas_LSS/extract_roi_betas_fast.m` (`trialInfoOnly`), from the cleaned trial table |
| `glm_univariate` | S | Univariate GLM (cue- and feedback-locked) | `Univariate_GLM/glm_firstlevel_univariate_train.m`, `make_subject_brainmask.m` |
| `glm_parametric` | S | Parametric modulation GLM | `Parametric_GLM/glm_firstlevel_parametric.m`, `glm_firstlevel_pm_seltime.m` |
| `normalise_contrasts` | S | Contrasts warped to MNI | `Univariate_GLM/normalise_contrasts.m` |
| `gm_mask` | G | Group grey-matter mask | `Group_GM_mask/make_group_gm_mask.m` |
| `group_univariate` | G | One-sample t-tests, GM mask | `Univariate_GLM/glm_secondlevel_univariate.m` |
| `group_parametric` | G | Second level of the parametric models | `Parametric_GLM/glm_secondlevel_parametric.m`, `glm_secondlevel_pm_seltime.m` |
| `functional_rois` | G | Functional ROIs: group clusters to native space; TrainContrasts intersection | `ROI_definition/create_peak_masks.m`, `make_intersection_mask.m` |
| `cluster_reports` | G | Clusters passing cluster-level FDR, for every second-level contrast | `create_peak_masks.m` (`warp` false) → `<contrast>/clusters_FDR/peaks_summary.txt` |
| `lss_betas` | S | LS-S single-trial estimates | `Single_trial_betas_LSS/extract_wholebrain_betas.m` |
| `trial_betas_nii` | S | Single-trial images for The Decoding Toolbox | `Single_trial_betas_LSS/write_trial_betas_nii.m` |
| `lsa_betas` | S | ROI-based univariate analysis (LS-A) | `ROI_univariate/extract_roi_betas_lsa.m` |
| `lss_roi_extract` | S | Single-trial betas averaged within every ROI | `Single_trial_betas_LSS/extract_roi_betas_from_wholebrain.m` |
| `mvpa_decode` | S | Baseline vs UPDATE decoding; DG permutation null | `MVPA/tdt_roi_baseline_vs_swap.m`, `roi_decoding_permutation.m`, `read_roi_mask.m` |
| `group_mvpa` | G | t-test and Wilcoxon vs chance, Benjamini–Hochberg; group permutation null with maximum-statistic family-wise correction | `MVPA/tdt_roi_swap3_group.m`, `roi_decoding_permutation_group.m` |
| `group_roi_activation` | G | ROI condition comparisons (t-tests) | `ROI_univariate/run_hippo_activation_group_train.m` |
| `distance_coding` | G | Linear model: grid distance + update type | `ROI_univariate/run_tail_distance_modulation.m`, `export_update_betas_distance.m` |
| `connectivity` | G | Functional connectivity, correlation method | `Connectivity/run_betaseries_roi_connectivity.m` |
| `plots` | G | Figures | `Plotting/*` |
| `summary` | G | Pipeline report | `pipeline/pipeline_summary.m` |

Shared code:
- `pipeline/run_step.m`: the driver.
- `utils/load_trials.m`: reads a participant's cleaned trial table (whole table, or one run as an events struct).
- `Behaviour/clean_behavior.py`: makes the cleaned tables (run locally, not part of the pipeline).
- `Behaviour/compare_trials_with_old_tsv.m`: one-off check of the new tables against the old inputs.
- `Behaviour/load_output_tsv.m`: the old reader for the transposed event TSVs, kept only for that check.
- `utils/mega_subjects.m`, `mega_subject_report.m`, `mega_folder_tag.m`: subject list, subject reports and mask-folder names.

## What changed from the hand-run version (2026-12-03)

The original folder is in `../used_code_backup_before_refactor_2026-12-03.tar.gz`.

- **Settings moved into the settings files.** The scripts no longer contain:
  - fixed SPM or TDT paths;
  - hand-edited folders (`normalise_contrasts` was fixed to `swap_events`, `warp_masks_to_native` had its output folder fixed);
  - commented-out alternatives;
  - default mask sets (`Train_dlPFC`, `UpdateClusters`).
- **Launchers replaced.** The old per-script `.slurm` and `.sh` files are in `../code/_replaced_launchers/`. `slurm/run_step.slurm` and `submit_all.sh` replace them.
- **Preprocessing paths.** Preprocessing now reads `rawdata/` and writes `derivatives/preprocessing/` directly, so files no longer need moving by hand.
- **Segmentation.** It now has its own script (`segment_t1w.m`). The old `normalise_dartel.m`, which also normalised the functional images, is back in `../code/Preprocessing/`.
- **First-level output folder.** Parametric and selection-time models now write to `firstlevelIndividual/`, which is where the group scripts read them.
- **Selection-time group analysis.** `glm_secondlevel_pm_seltime` now uses the group GM mask, writes to `secondlevelFinal/` and writes the [−1] contrast as well.
- **Subfield masks.**
  - Read from `derivatives/subfield_masks/<sub>`, which `extract_subfields` writes, instead of `rawdata/<sub>/anat/rois`.
  - The QC image `rT2_<sub>.nii` now goes to `rois_coreg_qc/`, so it is no longer picked up as an ROI.
- **Decoding ROIs.** `roi_decoding_permutation` finds its masks in `rois_coreg/` directly. It no longer depends on the RSA script `rsa_content_similarity.m`; `resolve_roi_spec.m` is back in `../code/Connectivity/`.
- **Connectivity.**
  - New `prefixRoiNames` option: cluster masks from different contrasts get distinct names.
  - New `roiExclude` option: BA35/BA36 are left out.
  - Output goes to `derivatives/betaseries_connectivity/`.
- **Distance coding.** Adds the model in the Methods, `beta ~ distance + update type` (per-participant OLS and a mixed model), as sheet `DistanceRowModel`.
- **Pair figures.** Auto mode (pairs passing FDR) or list mode (CSV). Values are read from the main analysis.
- **Re-runs.** With `overwrite = true`, earlier masks and cluster tables are moved to a `_previous_<time>` subfolder rather than deleted.
- **Behavioural input.** Every script now reads the cleaned trial table (`load_trials.m`) instead of the transposed event TSVs in `rawdata/<sub>/func/` or the raw files in `rawdata/behavior/`.
  - Columns are read by name, so the old ambiguity about TSV row 9 (selection time, but loaded as `steps`) is gone. `trialInfo.steps` is now the real step count; selection time is `trialInfo.selection_time`, and `plot_pmod_roi_slopes` uses it.
  - Category order now follows `type` in `participants.tsv` (the old reader assumed Animals = runs 1–3 for everyone).
  - The swap labels are in the table, so the `swap_labels` step is gone. `label_swap_baseline_trials.m` and `add_swap_labels.m` are in `../code/_replaced_launchers/MVPA/`.
  - Grid distance and same/different row come from the table, so `run_tail_distance_modulation` no longer reads the behavioural files.

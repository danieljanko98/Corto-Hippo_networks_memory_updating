function cfg = mega_config()
% MEGA_CONFIG  Every setting of the MEGA analysis pipeline, in one place.
%
% The analysis scripts take all paths, contrasts, ROI sets and thresholds
% from here (through run_step.m). Nothing in the analysis scripts needs to be
% edited or commented in/out to run the analyses in the Methods.
%
% Cluster-side settings (environment script, MATLAB module, SLURM resources)
% are in slurm/cluster_settings.sh.
%
% Placeholders: SUB in a path is replaced by the participant label
% ('sub-xq51') wherever it is used.
%
% Daniel Janko, 2026

%% ── Paths ────────────────────────────────────────────────────────────────
cfg.root        = '/data/projects/mega';                 % holds rawdata/ and derivatives/
cfg.code        = '/data/projects/mega/code';            % this folder
cfg.spm         = '/software/current/matlab_toolboxes/spm12';
cfg.tdt         = '/software/experimental/matlab_toolboxes/tdt_3.999I/decoding_toolbox';
cfg.rawdata     = fullfile(cfg.root, 'rawdata');
cfg.derivatives = fullfile(cfg.root, 'derivatives');
% Cleaned behaviour: one table per participant, <trials>/<sub>/<sub>_trials.tsv,
% written locally by Behaviour/clean_behavior.py and copied here. Every
% analysis reads its behavioural information from these tables (load_trials.m).
cfg.trials      = fullfile(cfg.derivatives, 'trials');
cfg.logs        = fullfile(cfg.derivatives, 'pipeline_logs');

%% ── Re-running ───────────────────────────────────────────────────────────
% true: every step recomputes its output. Earlier masks and cluster tables
% that could otherwise be picked up by mistake are moved to a _previous_<time>
% subfolder rather than deleted. false: steps that support it keep existing
% output (useful to resume after a crash).
cfg.overwrite = true;

%% ── Participants ─────────────────────────────────────────────────────────
% Every participant in rawdata/participants.tsv is processed. No exclusions:
% a participant whose data for a step are missing or unusable is skipped for
% that step and reported (pipeline_logs/<step>/ and subjects.tsv files in
% the group output folders).

%% ── Preprocessing ────────────────────────────────────────────────────────
% Forward deformation field written by segment_t1w.m (segmentation of the
% T1w resliced to the functional grid).
cfg.deformPattern = 'y_rsub-*_T1w.nii';

%% ── Hippocampal subfields ────────────────────────────────────────────────
cfg.subfields.segPattern = 'layer_002*.nii*';            % ITK-SNAP segmentation in rawdata/SUB/anat/
cfg.subfields.maskDir    = fullfile(cfg.derivatives, 'subfield_masks', 'SUB');  % binary masks, T2w space
cfg.subfields.coregDir   = fullfile(cfg.derivatives, 'rois_coreg', 'SUB');      % masks on the functional grid
% The a-priori subfield ROIs (ROI activation and connectivity)
cfg.subfields.rois = {'CA1_L','CA1_R','CA2_L','CA2_R','CA3_L','CA3_R', ...
                      'DG_L','DG_R','ErC_L','ErC_R','PhC_L','PhC_R', ...
                      'Sub_L','Sub_R','Tail_L','Tail_R'};
% Labels extracted but not among the a-priori ROIs
cfg.subfields.notAnalysed = {'BA35_L','BA35_R','BA36_L','BA36_R'};

%% ── Univariate GLM ───────────────────────────────────────────────────────
cfg.univariate.types = {'cue', 'feedback'};              % both event lockings

%% ── Parametric modulation GLM ────────────────────────────────────────────
% (1) RT on the following trial            -> pm_postswap_rt
% (2) total search time, following trial   -> pm_postswap
% (3) search time on the current trial     -> pm_seltime (separate script)
% (4) THINGS similarity V1/V2/V4/IT         -> pm_simV1 ... pm_simIT
cfg.parametric.types   = {'pm_postswap_rt', 'pm_postswap', ...
                          'pm_simV1', 'pm_simV2', 'pm_simV4', 'pm_simIT'};
cfg.parametric.seltime = 'pm_seltime';

%% ── Normalisation of first-level contrasts ───────────────────────────────
cfg.normalise.voxSize = [2 2 2];

%% ── Group grey-matter mask ───────────────────────────────────────────────
cfg.gmMask.threshold = 0.5;
cfg.gmMask.voxSize   = [2 2 2];

%% ── Cluster thresholds (functional ROIs and cluster reports) ─────────────
% Voxel-level p < .001 uncorrected, cluster-level FDR < .05 (Methods).
% minClusterK is a pre-filter on cluster size before the FDR step (the
% create_peak_masks default; the last manual run used 10).
cfg.clusters.pCFT         = 0.001;
cfg.clusters.clusterCorr  = 'FDR';
cfg.clusters.clusterAlpha = 0.05;
cfg.clusters.minClusterK  = 25;

%% ── Functional ROIs ──────────────────────────────────────────────────────
% Every surviving cluster of these group contrasts becomes an ROI, warped to
% each participant's native space with the inverse of the forward
% deformation field. Native masks: derivatives/masks/native/SUB/<glm>/<contrast>/
cfg.froi.glm       = 'feedback';
cfg.froi.contrasts = {'Update_gt_NoUpdate', 'Train_gt_NoUpdate_feedback', 'Train_gt_Update_feedback'};
% Intersection of Train > NoUpdate and Train > Update, split into clusters.
% Native masks: derivatives/masks/native/SUB/TrainContrasts/
cfg.froi.intersection.name      = 'TrainContrasts';
cfg.froi.intersection.A         = 'Train_gt_NoUpdate_feedback';
cfg.froi.intersection.B         = 'Train_gt_Update_feedback';
cfg.froi.intersection.minVoxels = 20;

%% ── ROI-based univariate analysis (LS-A) ─────────────────────────────────
cfg.roiActivation.roiDirs   = {cfg.subfields.coregDir};
cfg.roiActivation.rois      = cfg.subfields.rois;
cfg.roiActivation.outputDir = fullfile(cfg.derivatives, 'hippo_activation', 'group');

%% ── Distance coding ──────────────────────────────────────────────────────
cfg.distance.rois      = {'Tail_L', 'Tail_R'};
cfg.distance.outputDir = fullfile(cfg.derivatives, 'tail_distance_modulation');

%% ── Functional connectivity (beta-series correlation) ────────────────────
fdir = @(c) fullfile(cfg.derivatives, 'masks', 'native', 'SUB', cfg.froi.glm, c);
cfg.connectivity.maskDirs = [{cfg.subfields.coregDir}, ...
    cellfun(fdir, cfg.froi.contrasts, 'UniformOutput', false), ...
    {fullfile(cfg.derivatives, 'masks', 'native', 'SUB', cfg.froi.intersection.name)}];
cfg.connectivity.roiExclude   = cfg.subfields.notAnalysed;
cfg.connectivity.globalDemean = true;
cfg.connectivity.outputDir    = fullfile(cfg.derivatives, 'betaseries_connectivity');

%% ── Multivoxel pattern analysis ──────────────────────────────────────────
cfg.mvpa.tdtPrefix  = 'tdt_roi_basevsswap_';             % written by tdt_roi_baseline_vs_swap
cfg.mvpa.outputDir  = fullfile(cfg.derivatives, 'decoding_results');
cfg.mvpa.permRois   = {'DG_L', 'DG_R'};                  % empirical null
cfg.mvpa.nPerm      = 1000;
cfg.mvpa.nGroupPerm = 10000;

%% ── Figures ──────────────────────────────────────────────────────────────
% Beta-series pair figures: 'auto' = every pair passing selectBy < alpha in
% the results; 'list' = the pairs in config/betaseries_pairs.csv; 'both'.
cfg.plots.connectivity.mode     = 'auto';
cfg.plots.connectivity.selectBy = 'q_FDR';
cfg.plots.connectivity.alpha    = 0.05;
cfg.plots.connectivity.listFile = fullfile(cfg.code, 'config', 'betaseries_pairs.csv');
% Distance-coding figure layout
cfg.plots.distance = {'cloudSizeCm', [10 8], 'slopeSizeCm', [5 8], 'labelPad', [-0.22 -0.18]};
% Parametric slopes, one figure per row: {first-level analysis, contrast}.
% ROIs are that contrast's own group clusters (marked as circular in the
% figure); rows whose contrast has no surviving cluster are skipped.
cfg.plots.pmod = { ...
    'pm_postswap_rt', 'UPDATE_postsearch_pmod_gt_baseline'; ...
    'pm_postswap',    'UPDATE_postsearch_pmod_gt_baseline'; ...
    'pm_seltime',     'UPDATE_pmod_gt_zero'; ...
    'pm_simV1',       'UPDATE_simV1_pmod_gt_baseline'; ...
    'pm_simV2',       'UPDATE_simV2_pmod_gt_baseline'; ...
    'pm_simV4',       'UPDATE_simV4_pmod_gt_baseline'; ...
    'pm_simIT',       'UPDATE_simIT_pmod_gt_baseline'};
end

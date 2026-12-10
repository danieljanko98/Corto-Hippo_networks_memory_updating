function glm_secondlevel_parametric(bidsPath, analysisType)
% GLM_SECONDLEVEL_PARAMETRIC  Group-level (2nd-level) analysis for the
%                              parametric first-level GLMs.
%
% Runs a one-sample t-test across subjects for every contrast produced by
% glm_firstlevel_parametric.m.  Contrast images are looked up by name from
% each subject's SPM.mat rather than by a fixed index, because missing
% conditions (e.g. no valid UPDATE trials in pm_dis) shift the con_ numbering.
%
% PM_POSTSWAP contrasts (8):
%   UPDATE_postsearch_base_gt_baseline       — main UPDATE effect
%   baseline_gt_UPDATE_postsearch_base       — reverse
%   UPDATE_postsearch_pmod_gt_baseline       — post-swap search-time modulation
%   baseline_gt_UPDATE_postsearch_pmod       — reverse
%   UPDATE_postsearch_base_gt_NOUPDATE_base  — UPDATE vs NOUPDATE
%   NOUPDATE_base_gt_UPDATE_postsearch_base  — reverse
%   UPDATE_postsearch_pmod_gt_NOUPDATE_base  — search-time modulation vs NOUPDATE
%   NOUPDATE_base_gt_UPDATE_postsearch_pmod  — reverse
%
% PM_POSTSWAP_RT contrasts (8, same names — pmod is RT(t+1) only):
%   UPDATE_postsearch_base_gt_baseline
%   baseline_gt_UPDATE_postsearch_base
%   UPDATE_postsearch_pmod_gt_baseline       — RT(t+1) modulation vs baseline
%   baseline_gt_UPDATE_postsearch_pmod
%   UPDATE_postsearch_base_gt_NOUPDATE_base
%   NOUPDATE_base_gt_UPDATE_postsearch_base
%   UPDATE_postsearch_pmod_gt_NOUPDATE_base  — RT(t+1) modulation vs NOUPDATE
%   NOUPDATE_base_gt_UPDATE_postsearch_pmod
%
% PM_RT contrasts (5):
%   RECALL_pmod_gt_zero           — RT modulation during recall (> baseline)
%   zero_gt_RECALL_pmod           — negative RT modulation
%   RECALL_base_gt_ENCODING_base  — mean recall > mean encoding activation
%   ENCODING_base_gt_RECALL_base  — mean encoding > mean recall activation
%   RECALL_pmod_gt_ENCODING_pmod  — RT pmod > encoding pmod
%                                   (reduces to RECALL_pmod_gt_zero because
%                                    the constant ENCODING pmod is degenerate)
%
% PM_DIS contrasts (4):
%   UPDATE_base_gt_baseline       — main effect of UPDATE feedback events
%   baseline_gt_UPDATE_base       — negative UPDATE main effect
%   UPDATE_pmod_gt_baseline       — dissimilarity-index modulation of UPDATE
%   baseline_gt_UPDATE_pmod       — negative dissimilarity modulation
%
% PM_SURPRISE contrasts (20):
%   TRAIN_base_gt_baseline         / baseline_gt_TRAIN_base
%   TRAIN_pmod_gt_baseline         / baseline_gt_TRAIN_pmod
%   UPDATE_base_gt_baseline        / baseline_gt_UPDATE_base
%   UPDATE_pmod_gt_baseline        / baseline_gt_UPDATE_pmod
%   NOUPDATE_base_gt_baseline      / baseline_gt_NOUPDATE_base
%   NOUPDATE_pmod_gt_baseline      / baseline_gt_NOUPDATE_pmod
%   UPDATE_base_gt_NOUPDATE_base   / NOUPDATE_base_gt_UPDATE_base
%   UPDATE_pmod_gt_NOUPDATE_pmod   / NOUPDATE_pmod_gt_UPDATE_pmod
%   TRAIN_pmod_gt_UPDATE_pmod      / UPDATE_pmod_gt_TRAIN_pmod
%   TRAIN_pmod_gt_NOUPDATE_pmod    / NOUPDATE_pmod_gt_TRAIN_pmod
%
% Results saved to:
%   <bidsPath>/derivatives/secondlevel/pm_rt/<contrast_name>/
%   <bidsPath>/derivatives/secondlevel/pm_dis/<contrast_name>/
%   <bidsPath>/derivatives/secondlevel/pm_surprise/<contrast_name>/
%
% Usage:
%   glm_secondlevel_parametric(bidsPath)
%   glm_secondlevel_parametric(bidsPath, 'pm_rt')
%   glm_secondlevel_parametric(bidsPath, 'pm_dis')
%   glm_secondlevel_parametric(bidsPath, 'pm_postswap')
%   glm_secondlevel_parametric(bidsPath, 'pm_postswap_rt')
%   glm_secondlevel_parametric(bidsPath, 'pm_simV1')
%   glm_secondlevel_parametric(bidsPath, 'pm_simV2')
%   glm_secondlevel_parametric(bidsPath, 'pm_simV4')
%   glm_secondlevel_parametric(bidsPath, 'pm_simIT')
%   glm_secondlevel_parametric(bidsPath, 'pm_surprise')
%   glm_secondlevel_parametric(bidsPath, 'both')   % default
%
% Inputs:
%   bidsPath     - BIDS root directory (string)
%   analysisType - 'pm_rt' | 'pm_dis' | 'pm_postswap' | 'pm_postswap_rt'
%                  | 'pm_simV1' | 'pm_simV2' | 'pm_simV4' | 'pm_simIT'
%                  | 'pm_surprise' | 'both' (default: 'both')
%
% Subject list is read from <bidsPath>/participants.tsv automatically.
%
% Dependencies: SPM12.
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Setup
%% -------------------------------------------------------------------------

if nargin < 2 || isempty(analysisType)
    analysisType = 'both';
end
validTypes = {'pm_rt', 'pm_dis', 'pm_postswap', 'pm_postswap_rt', ...
              'pm_simV1', 'pm_simV2', 'pm_simV4', 'pm_simIT', ...
              'pm_surprise', 'both'};
if ~ismember(analysisType, validTypes)
    error('analysisType must be one of: %s.', strjoin(validTypes, ', '));
end

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

% Load subject list from participants.tsv
subLabels = mega_subjects(bidsPath);   % rawdata/participants.tsv, 'sub-' prefix handled
fprintf('Subjects loaded from participants.tsv: %d\n', numel(subLabels));

%% -------------------------------------------------------------------------
%  Contrast definitions
%  Each row: {analysisTypeStr, contrastName}
%  Images are resolved by name from each subject's SPM.mat.
%% -------------------------------------------------------------------------

pmRtContrasts = {
    'pm_rt',  'RECALL_pmod_gt_zero';
    'pm_rt',  'zero_gt_RECALL_pmod';
    'pm_rt',  'RECALL_base_gt_ENCODING_base';
    'pm_rt',  'ENCODING_base_gt_RECALL_base';
    'pm_rt',  'RECALL_pmod_gt_ENCODING_pmod';
};

pmPostswapContrasts = {
    'pm_postswap', 'UPDATE_postsearch_base_gt_baseline';
    'pm_postswap', 'baseline_gt_UPDATE_postsearch_base';
    'pm_postswap', 'UPDATE_postsearch_pmod_gt_baseline';
    'pm_postswap', 'baseline_gt_UPDATE_postsearch_pmod';
    'pm_postswap', 'UPDATE_postsearch_base_gt_NOUPDATE_base';
    'pm_postswap', 'NOUPDATE_base_gt_UPDATE_postsearch_base';
    'pm_postswap', 'UPDATE_postsearch_pmod_gt_NOUPDATE_base';
    'pm_postswap', 'NOUPDATE_base_gt_UPDATE_postsearch_pmod';
};

pmPostswapRtContrasts = {
    'pm_postswap_rt', 'UPDATE_postsearch_base_gt_baseline';
    'pm_postswap_rt', 'baseline_gt_UPDATE_postsearch_base';
    'pm_postswap_rt', 'UPDATE_postsearch_pmod_gt_baseline';
    'pm_postswap_rt', 'baseline_gt_UPDATE_postsearch_pmod';
    'pm_postswap_rt', 'UPDATE_postsearch_base_gt_NOUPDATE_base';
    'pm_postswap_rt', 'NOUPDATE_base_gt_UPDATE_postsearch_base';
    'pm_postswap_rt', 'UPDATE_postsearch_pmod_gt_NOUPDATE_base';
    'pm_postswap_rt', 'NOUPDATE_base_gt_UPDATE_postsearch_pmod';
};

pmDisContrasts = {
    'pm_dis', 'UPDATE_base_gt_baseline';
    'pm_dis', 'baseline_gt_UPDATE_base';
    'pm_dis', 'UPDATE_pmod_gt_baseline';
    'pm_dis', 'baseline_gt_UPDATE_pmod';
    'pm_dis', 'UPDATE_base_gt_NOSWAP_base';
    'pm_dis', 'NOSWAP_base_gt_UPDATE_base';
    'pm_dis', 'UPDATE_pmod_gt_NOSWAP_base';
    'pm_dis', 'NOSWAP_base_gt_UPDATE_pmod';
};

% Similarity analyses: base contrast names are shared with pm_dis; pmod
% contrast names are area-specific (e.g. UPDATE_simV1_pmod_gt_baseline).
% Built programmatically to match what define_pm_sim_contrasts() produces.
simAreas = {'V1', 'V2', 'V4', 'IT'};
pmSimContrasts = {};
for aIdx = 1:numel(simAreas)
    a     = simAreas{aIdx};
    aType = ['pm_sim' a];
    conNames = {
        'UPDATE_base_gt_baseline';
        'baseline_gt_UPDATE_base';
        ['UPDATE_sim' a '_pmod_gt_baseline'];
        ['baseline_gt_UPDATE_sim' a '_pmod'];
        'UPDATE_base_gt_NOSWAP_base';
        'NOSWAP_base_gt_UPDATE_base';
        ['UPDATE_sim' a '_pmod_gt_NOSWAP_base'];
        ['NOSWAP_base_gt_UPDATE_sim' a '_pmod'];
    };
    for cIdx = 1:numel(conNames)
        pmSimContrasts(end+1, :) = {aType, conNames{cIdx}}; %#ok<AGROW>
    end
end

% pm_surprise: training-only GLM, inverse presentation-count modulation.
pmSurpriseContrasts = {
    'pm_surprise', 'TRAIN_base_gt_baseline';
    'pm_surprise', 'baseline_gt_TRAIN_base';
    'pm_surprise', 'TRAIN_pmod_gt_baseline';
    'pm_surprise', 'baseline_gt_TRAIN_pmod';
};

switch analysisType
    case 'pm_rt';          contrastQueue = pmRtContrasts;
    case 'pm_dis';         contrastQueue = pmDisContrasts;
    case 'pm_postswap';    contrastQueue = pmPostswapContrasts;
    case 'pm_postswap_rt'; contrastQueue = pmPostswapRtContrasts;
    case {'pm_simV1','pm_simV2','pm_simV4','pm_simIT'}
                           contrastQueue = pmSimContrasts(strcmp(pmSimContrasts(:,1), analysisType), :);
    case 'pm_surprise';    contrastQueue = pmSurpriseContrasts;
    otherwise;             contrastQueue = [pmRtContrasts; pmDisContrasts; ...
                                            pmPostswapContrasts; pmPostswapRtContrasts; ...
                                            pmSimContrasts; pmSurpriseContrasts];
end

%% -------------------------------------------------------------------------
%  Group GM mask
%% -------------------------------------------------------------------------

gmwmMask = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', 'masks', 'group_gm_mask_thr50.nii');

%% -------------------------------------------------------------------------
%  Main loop: one-sample t-test per contrast
%% -------------------------------------------------------------------------

nTotal  = size(contrastQueue, 1);

fprintf('\nTotal contrasts to run: %d\n', nTotal);

for cIdx = 1:nTotal
    aType   = contrastQueue{cIdx, 1};
    conName = contrastQueue{cIdx, 2};

    fprintf('\n[%d/%d] %s / %s\n', cIdx, nTotal, aType, conName);

    outDir = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', aType, conName);
    if ~exist(outDir, 'dir'); mkdir(outDir); end

    % ---- Collect contrast images by name across subjects -----------------
    % Prefer normalised wcon_*.nii (written by normalise_contrasts.m); fall
    % back to con_*.nii for subjects not yet normalised.
    conImages   = {};
    missingSubs = {};

    for s = 1:numel(subLabels)
        spmMat = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', ...
                          subLabels{s}, aType, 'SPM.mat');

        if ~exist(spmMat, 'file')
            missingSubs{end+1} = [subLabels{s} ' (no SPM.mat)']; %#ok<AGROW>
            continue
        end

        [conFile, conIdx] = find_con_by_name(spmMat, conName);

        if isempty(conFile)
            missingSubs{end+1} = [subLabels{s} ' (contrast not found)']; %#ok<AGROW>
            continue
        end

        % Require normalised wcon (MNI space) — native con_*.nii cannot be
        % used for group analysis because each subject has a different voxel grid.
        spmDir = fileparts(spmMat);
        wFile  = fullfile(spmDir, sprintf('wcon_%04d.nii', conIdx));
        if ~exist(wFile, 'file')
            missingSubs{end+1} = [subLabels{s} ' (wcon missing — run normalise_parametric_contrasts first)']; %#ok<AGROW>
            continue
        end
        imgFile = wFile;

        conImages{end+1} = [imgFile ',1']; %#ok<AGROW>
    end

    if ~isempty(missingSubs)
        warning('[%s/%s] Excluded %d subject(s): %s', ...
            aType, conName, numel(missingSubs), strjoin(missingSubs, ' | '));
    end

    nSubs = numel(conImages);
    fprintf('  Subjects included: %d / %d\n', nSubs, numel(subLabels));
    skipLab = regexp(missingSubs, '^\S+', 'match', 'once');
    skipWhy = regexprep(missingSubs, '^\S+\s*', '');
    mega_subject_report(fullfile(outDir, 'subjects.tsv'), bidsPath, ...
        regexp(conImages, 'sub-[^\\/]+', 'match', 'once'), skipLab, skipWhy);

    if nSubs < 5
        warning('[%s/%s] Only %d subject(s) with valid data — skipping (need >= 5).', ...
            aType, conName, nSubs);
        continue
    end

    run_onesample_ttest(conImages, outDir, conName, gmwmMask);
end

fprintf('\n=== Second-level parametric analysis complete ===\n');
fprintf('Results in %s/derivatives/secondlevel/\n', bidsPath);

end  % function glm_secondlevel_parametric


%% =========================================================================
%  Find contrast image path by name from an SPM.mat
%% =========================================================================

function [conFile, conIdx] = find_con_by_name(spmMatFile, targetName)
% Load SPM.mat and return the full path to the con_XXXX.nii matching
% targetName, plus the contrast index.  Returns '' and 0 if not found.
%
% Path is always constructed from the actual directory containing SPM.mat
% rather than from xCon(k).Vcon.fname, which SPM12 often stores as a
% relative path or a path from the original estimation machine — both of
% which break exist() checks.
conFile = '';
conIdx  = 0;
try
    S = load(spmMatFile, 'SPM');
    if ~isfield(S, 'SPM') || ~isfield(S.SPM, 'xCon')
        return
    end
    spmDir = fileparts(spmMatFile);   % reliable regardless of where SPM was run
    xCon   = S.SPM.xCon;
    for k = 1:numel(xCon)
        if strcmp(xCon(k).name, targetName)
            conFile = fullfile(spmDir, sprintf('con_%04d.nii', k));
            conIdx  = k;
            return
        end
    end
catch ME
    warning('Could not read %s: %s', spmMatFile, ME.message);
end
end


%% =========================================================================
%  Specify, estimate, and contrast a one-sample t-test
%% =========================================================================

function run_onesample_ttest(conImages, outDir, conName, gmwmMask)
% Specify one-sample t-test, estimate, and write group-level contrasts [1]
% and [-1].  Uses GM x coverage mask identical to glm_secondlevel_univariate.m.

spmMatFile = fullfile(outDir, 'SPM.mat');
if exist(spmMatFile, 'file'); delete(spmMatFile); end

% --- Build analysis mask: GM mask intersected with coverage mask
analysisMask = make_analysis_mask(conImages, gmwmMask, 0.8, outDir, conName);

% --- Specify
specJob = {};
specJob{1}.spm.stats.factorial_design.dir              = {outDir};
specJob{1}.spm.stats.factorial_design.des.t1.scans     = conImages';
specJob{1}.spm.stats.factorial_design.cov              = struct('c',{}, 'cname',{}, 'iCFI',{}, 'iCC',{});
specJob{1}.spm.stats.factorial_design.multi_cov        = struct('files',{}, 'iCFI',{}, 'iCC',{});
specJob{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
specJob{1}.spm.stats.factorial_design.masking.im       = 0;
specJob{1}.spm.stats.factorial_design.masking.em       = {analysisMask};
specJob{1}.spm.stats.factorial_design.globalc.g_omit   = 1;
specJob{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
specJob{1}.spm.stats.factorial_design.globalm.glonorm  = 1;
spm_jobman('run', specJob);

% --- Estimate
estJob{1}.spm.stats.fmri_est.spmmat           = {spmMatFile};
estJob{1}.spm.stats.fmri_est.write_residuals  = 0;
estJob{1}.spm.stats.fmri_est.method.Classical = 1;
spm_jobman('run', estJob);

% --- Group-level contrasts: positive and negative directions
conJob{1}.spm.stats.con.spmmat              = {spmMatFile};
conJob{1}.spm.stats.con.consess{1}.tcon.name    = conName;
conJob{1}.spm.stats.con.consess{1}.tcon.convec  = 1;
conJob{1}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
conJob{1}.spm.stats.con.consess{2}.tcon.name    = ['neg_' conName];
conJob{1}.spm.stats.con.consess{2}.tcon.convec  = -1;
conJob{1}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
conJob{1}.spm.stats.con.delete = 1;
spm_jobman('run', conJob);

fprintf('  Done. SPM.mat → %s\n', outDir);
end


%% =========================================================================
%  Helper: GM mask ∩ coverage mask
%% =========================================================================

function maskPath = make_analysis_mask(conImages, gmwmMask, minCoverage, outDir, conName)
% MAKE_ANALYSIS_MASK  Intersect the GM mask with a data-coverage mask.
%
% Coverage mask: voxels where the fraction of subjects with valid
% (non-NaN, non-zero) wcon data >= minCoverage are retained.

maskPath = fullfile(outDir, sprintf('mask_%s.nii', conName));

if exist(maskPath, 'file')
    return;
end

nSubs = numel(conImages);

% Load GM mask
Vgm  = spm_vol(gmwmMask);
Ygm  = spm_read_vols(Vgm) > 0;

% Accumulate valid-voxel counts across subjects
Yvalid = zeros(Vgm.dim, 'single');
for i = 1:nSubs
    fname = conImages{i};
    if numel(fname) > 2 && strcmp(fname(end-1:end), ',1')
        fname = fname(1:end-2);
    end
    V = spm_vol(fname);
    Y = spm_read_vols(V);
    Yvalid = Yvalid + single(~isnan(Y) & Y ~= 0);
end

% Coverage fraction per voxel
Ycoverage = Yvalid / nSubs;

% Intersection: GM and sufficient coverage
Ymask = single(Ygm & (Ycoverage >= minCoverage));

nExcluded = sum(Ygm(:)) - sum(Ymask(:));
fprintf('  Coverage mask (>= %.0f%%): %d GM voxels retained, %d excluded (poor coverage).\n', ...
    minCoverage * 100, sum(Ymask(:) > 0), nExcluded);

Vout         = Vgm;
Vout.fname   = maskPath;
Vout.dt      = [spm_type('uint8') 0];
Vout.descrip = sprintf('GM x coverage>=%.0f%% mask (%s)', minCoverage * 100, conName);
spm_write_vol(Vout, Ymask);

end  % make_analysis_mask

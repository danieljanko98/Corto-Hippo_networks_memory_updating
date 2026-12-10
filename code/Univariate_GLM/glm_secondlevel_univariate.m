function glm_secondlevel_univariate(bidsPath, analysisType, coverageReport)
% GLM_SECONDLEVEL_UNIVARIATE  Group-level (2nd-level) analysis for all
%                              first-level univariate contrasts.
%
% Runs a one-sample t-test across subjects for every contrast produced by
% glm_firstlevel_univariate.m, for the cue GLM, the feedback GLM, the
% success-split GLM, or all three.
%
% CUE GLM contrasts (8):
%   con_0001  UPDATE_gt_NoUPDATE
%   con_0002  NoUPDATE_gt_UPDATE
%   con_0003  TRAIN_gt_NoUPDATE
%   con_0004  NoUPDATE_gt_TRAIN
%   con_0005  TRAIN_gt_AllCueOnsets
%   con_0006  AllCueOnsets_gt_TRAIN
%   con_0007  Correct_gt_Incorrect
%   con_0008  Incorrect_gt_Correct
%
% FEEDBACK GLM contrasts (12):
%   con_0001  RS_Update_gt_PostSwap          [primary RS hypothesis]
%   con_0002  RS_PostSwap_gt_Update
%   con_0003  Update_gt_NoUpdate
%   con_0004  NoUpdate_gt_Update
%   con_0005  Train_gt_NoUpdate_feedback
%   con_0006  NoUpdate_gt_Train_feedback
%   con_0007  Train_gt_SwapAndNoUpdate_feedback
%   con_0008  SwapAndNoUpdate_gt_Train_feedback
%   con_0009  Train_gt_Update_feedback
%   con_0010  Update_gt_Train_feedback
%   con_0011  PostSwap_gt_NoUpdate_feedback
%   con_0012  NoUpdate_gt_PostSwap_feedback
%
% SUCCESS GLM contrasts (6):
%   con_0001  UPDATE_success_gt_UPDATE_fail
%   con_0002  UPDATE_fail_gt_UPDATE_success
%   con_0003  UPDATE_success_gt_NOUPDATE
%   con_0004  NOUPDATE_gt_UPDATE_success
%   con_0005  UPDATE_fail_gt_NOUPDATE
%   con_0006  NOUPDATE_gt_UPDATE_fail
%
% TRAINING GLM contrasts (4):
%   con_0001  Train_gt_NoUpdate_feedback
%   con_0002  NoUpdate_gt_Train_feedback
%   con_0003  Train_gt_Update_feedback
%   con_0004  Update_gt_Train_feedback
%
%   Same feedback-onset design as the FEEDBACK GLM, but only the four
%   training comparisons are estimated, so they are renumbered 1-4 rather
%   than the 5, 6, 9, 10 they occupy in the feedback GLM.
%
%   These are CROSS-SESSION contrasts: FEEDBACK_TRAIN occurs only in
%   training runs (1, 4) and UPDATE/NOUPDATE only in swap runs (2,3,5,6),
%   so the effect is confounded with run and with anything differing
%   between sessions (drift, head position, arousal, time on task).
%   Interpret accordingly.
%
% Results saved to:
%   <bidsPath>/derivatives/secondlevel/cue/<contrast_name>/
%   <bidsPath>/derivatives/secondlevel/feedback/<contrast_name>/
%   <bidsPath>/derivatives/secondlevel/success/<contrast_name>/
%   <bidsPath>/derivatives/secondlevel/training/<contrast_name>/
%
% SWAP_FB_VS_CUE GLM contrasts (2):
%   con_0001  Feedback_gt_Cue_swap   [feedback > cue, correct non-training swap trials]
%   con_0002  Cue_gt_Feedback_swap
%
% Usage:
%   glm_secondlevel_univariate(bidsPath)
%   glm_secondlevel_univariate(bidsPath, 'cue')
%   glm_secondlevel_univariate(bidsPath, 'feedback')
%   glm_secondlevel_univariate(bidsPath, 'success')
%   glm_secondlevel_univariate(bidsPath, 'training')
%   glm_secondlevel_univariate(bidsPath, 'swap_fb_vs_cue')
%   glm_secondlevel_univariate(bidsPath, 'both')   % default: cue + feedback
%
% Inputs:
%   bidsPath       - BIDS root directory (string)
%   analysisType   - 'cue' | 'feedback' | 'success' | 'accuracy' | 'training'
%                    | 'swap_fb_vs_cue' | 'both' (default: 'both')
%   coverageReport - (optional, default false) if true, print and save a
%                    per-subject breakdown of how many group-GM voxels each
%                    subject lacks, and how many of the voxels EXCLUDED by the
%                    coverage mask each subject is responsible for. Written to
%                    coverage_report_<contrast>.csv in each contrast's outDir.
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
if nargin < 3 || isempty(coverageReport)
    coverageReport = false;
end
if ~ismember(analysisType, {'cue', 'feedback', 'success', 'accuracy', 'training', 'swap_fb_vs_cue', 'both'})
    error(['analysisType must be ''cue'', ''feedback'', ''success'', ''accuracy'', ' ...
           '''training'', ''swap_fb_vs_cue'', or ''both''.']);
end
spm_get_defaults('cmdline', true);   % suppress GUI dialogs on headless nodes

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');

subLabels = mega_subjects(bidsPath);   % rawdata/participants.tsv, 'sub-' prefix handled

%% -------------------------------------------------------------------------
%  Contrast definitions
%  Each entry: {glmType, conIndex, contrastName}
%  conIndex must match the order produced by glm_firstlevel_univariate.m.
%% -------------------------------------------------------------------------

cueContrasts = {
    1,  'UPDATE_gt_NoUPDATE';
    2,  'NoUPDATE_gt_UPDATE';
    3,  'TRAIN_gt_NoUPDATE';
    4,  'NoUPDATE_gt_TRAIN';
    5,  'TRAIN_gt_AllCueOnsets';
    6,  'AllCueOnsets_gt_TRAIN';
    7,  'Correct_gt_Incorrect';
    8,  'Incorrect_gt_Correct';
};

feedbackContrasts = {
    1,  'RS_Update_gt_PostSwap';
    2,  'RS_PostSwap_gt_Update';
    3,  'Update_gt_NoUpdate';
    4,  'NoUpdate_gt_Update';
    5,  'Train_gt_NoUpdate_feedback';
    6,  'NoUpdate_gt_Train_feedback';
    7,  'Train_gt_SwapAndNoUpdate_feedback';
    8,  'SwapAndNoUpdate_gt_Train_feedback';
    9,  'Train_gt_Update_feedback';
    10, 'Update_gt_Train_feedback';
    11, 'PostSwap_gt_NoUpdate_feedback';
    12, 'NoUpdate_gt_PostSwap_feedback';
};

% Contrast indices match the fixed order in define_success_contrasts().
successContrasts = {
    1,  'UPDATE_success_gt_UPDATE_fail';
    2,  'UPDATE_fail_gt_UPDATE_success';
    3,  'UPDATE_success_gt_NOUPDATE';
    4,  'NOUPDATE_gt_UPDATE_success';
    5,  'UPDATE_fail_gt_NOUPDATE';
    6,  'NOUPDATE_gt_UPDATE_fail';
};

% Contrast indices match the fixed order in define_swap_fb_vs_cue_contrasts().
swapFbVsCueContrasts = {
    1,  'Feedback_gt_Cue_swap';
    2,  'Cue_gt_Feedback_swap';
};

% Contrast indices match the fixed order in define_accuracy_contrasts().
accuracyContrasts = {
    1,  'Correct_gt_Incorrect_feedback';
    2,  'Incorrect_gt_Correct_feedback';
};

% Contrast indices match the fixed order in define_training_contrasts().
% NOTE: these numbers differ from the feedback GLM, where the same four
% comparisons are contrasts 5, 6, 9 and 10. The training GLM estimates only
% these four, so they are renumbered 1-4.
trainingContrasts = {
    1,  'Train_gt_NoUpdate_feedback';
    2,  'NoUpdate_gt_Train_feedback';
    3,  'Train_gt_Update_feedback';
    4,  'Update_gt_Train_feedback';
};

switch analysisType
    case 'cue'
        analysisQueue = {{'cue',     cueContrasts}};
    case 'feedback'
        analysisQueue = {{'feedback', feedbackContrasts}};
    case 'success'
        analysisQueue = {{'success',  successContrasts}};
    case 'accuracy'
        analysisQueue = {{'accuracy', accuracyContrasts}};
    case 'training'
        analysisQueue = {{'training', trainingContrasts}};
    case 'swap_fb_vs_cue'
        analysisQueue = {{'swap_fb_vs_cue', swapFbVsCueContrasts}};
    otherwise   % 'both' → cue + feedback + swap_fb_vs_cue; 'success' run separately
        analysisQueue = {{'cue', cueContrasts}; {'feedback', feedbackContrasts}; {'swap_fb_vs_cue', swapFbVsCueContrasts}};
end

%% -------------------------------------------------------------------------
%  Main loop: one-sample t-test per contrast
%% -------------------------------------------------------------------------

%% -------------------------------------------------------------------------
%  Group GM mask — average of individual normalised c1 maps, thresholded
%  at 0.5. Restricts second-level inference to grey matter voxels present
%  in at least half the sample, excluding ventricles and non-brain tissue.
%% -------------------------------------------------------------------------

gmwmMask = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', 'masks', 'group_gm_mask_thr50.nii');

nTotal  = sum(cellfun(@(a) size(a{2}, 1), analysisQueue));
counter = 0;

for aIdx = 1:numel(analysisQueue)
    glmType   = analysisQueue{aIdx}{1};
    contrasts = analysisQueue{aIdx}{2};

    fprintf('\n=== Second-level GLM: %s (%d contrasts) ===\n', ...
            upper(glmType), size(contrasts, 1));

    for cIdx = 1:size(contrasts, 1)
        conNum  = contrasts{cIdx, 1};
        conName = contrasts{cIdx, 2};
        counter = counter + 1;

        fprintf('\n[%d/%d] %s / %s\n', counter, nTotal, glmType, conName);

        % Output directory for this contrast
        outDir = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', ...
                          glmType, conName);
        if ~exist(outDir, 'dir'); mkdir(outDir); end

        % Collect first-level contrast images across subjects.
        % Prefer normalised wcon_*.nii (native-space workflow); fall back to
        % con_*.nii (images already in MNI, e.g. from DARTEL normalisation).
        wConFile = sprintf('wcon_%04d.nii', conNum);
        conFile  = sprintf('bcon_%04d.nii',  conNum);
        conImages = {};
        conLabels = {};
        missingSubs = {};

        for s = 1:numel(subLabels)
            subFirstDir = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', ...
                                   subLabels{s}, glmType);
            wPath = fullfile(subFirstDir, wConFile);
            cPath = fullfile(subFirstDir, conFile);
            if exist(wPath, 'file')
                conImages{end+1} = [wPath ',1']; %#ok<AGROW>
                conLabels{end+1} = subLabels{s}; %#ok<AGROW>
            elseif exist(cPath, 'file')
                conImages{end+1} = [cPath ',1']; %#ok<AGROW>
                conLabels{end+1} = subLabels{s}; %#ok<AGROW>
            else
                missingSubs{end+1} = subLabels{s}; %#ok<AGROW>
            end
        end

        if ~isempty(missingSubs)
            warning('[%s/%s] Missing contrast image for: %s', ...
                    glmType, conName, strjoin(missingSubs, ', '));
        end

        nSubs = numel(conImages);
        fprintf('  Subjects with data: %d / %d\n', nSubs, numel(subLabels));
        mega_subject_report(fullfile(outDir, 'subjects.tsv'), bidsPath, ...
            conLabels, missingSubs, ...
            repmat({'no normalised contrast image (wcon)'}, size(missingSubs)));

        if nSubs < 5
            warning('[%s/%s] Only %d subjects — skipping (need ≥ 5).', ...
                    glmType, conName, nSubs);
            continue
        end

        % Run one-sample t-test
        run_onesample_ttest(conImages, conLabels, outDir, conName, gmwmMask, coverageReport);
    end
end

fprintf('\n=== Second-level analysis complete ===\n');
fprintf('Results saved to %s/derivatives/secondlevel/\n', bidsPath);

end  % function glm_secondlevel_univariate


%% =========================================================================
%  Helper: specify, estimate, and contrast a one-sample t-test
%% =========================================================================

function run_onesample_ttest(conImages, conLabels, outDir, conName, gmwmMask, coverageReport)
% Specify one-sample t-test, estimate, define group-level contrast [1].
% Results thresholded at p < 0.001 uncorrected (cluster-level FDR q < 0.05
% is applied interactively in the SPM Results viewer).

spmMatFile = fullfile(outDir, 'SPM.mat');

% Pre-delete existing SPM.mat to avoid the interactive overwrite prompt
% (spm_run_factorial_design calls input() on headless nodes — crashes cluster)
if exist(spmMatFile, 'file'); delete(spmMatFile); end

% Optional diagnostic: per-subject coverage within the GM mask (which subjects
% lack data, and how many voxels fall below 80% coverage). Informational only —
% the GLM below uses the full GM mask as the explicit mask.
if nargin >= 6 && coverageReport
    report_coverage(conImages, conLabels, gmwmMask, 0.8, outDir, conName);
end

% --- Specify
specJob{1}.spm.stats.factorial_design.dir    = {outDir};
specJob{1}.spm.stats.factorial_design.des.t1.scans = conImages';
specJob{1}.spm.stats.factorial_design.cov       = struct('c',{}, 'cname',{}, 'iCFI',{}, 'iCC',{});
specJob{1}.spm.stats.factorial_design.multi_cov = struct('files',{}, 'iCFI',{}, 'iCC',{});
specJob{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
specJob{1}.spm.stats.factorial_design.masking.im         = 0;   % explicit mask handles coverage
specJob{1}.spm.stats.factorial_design.masking.em         = {gmwmMask};
specJob{1}.spm.stats.factorial_design.globalc.g_omit     = 1;
specJob{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
specJob{1}.spm.stats.factorial_design.globalm.glonorm    = 1;
spm_jobman('run', specJob);

% --- Estimate
estJob{1}.spm.stats.fmri_est.spmmat           = {spmMatFile};
estJob{1}.spm.stats.fmri_est.write_residuals  = 0;
estJob{1}.spm.stats.fmri_est.method.Classical = 1;
spm_jobman('run', estJob);

% --- Group-level contrast: [1] = effect > 0, [-1] = effect < 0
conJob{1}.spm.stats.con.spmmat = {spmMatFile};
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
%  Helper: per-subject coverage diagnostic
%% =========================================================================

function report_coverage(conImages, conLabels, gmwmMask, minCoverage, outDir, conName)
% For each subject, report how many group-GM voxels they LACK (NaN/zero in
% their first-level contrast image) and how many of the GM voxels that fall
% below <minCoverage> coverage they are responsible for. Identifies which
% subjects drive thin/excluded coverage. Console table + coverage_report_<con>.csv.
%
% Informational only — it does not change the analysis mask.

assert(exist(gmwmMask, 'file') == 2, 'Group GM mask not found: %s', gmwmMask);

Vgm   = spm_vol(gmwmMask);
Ygm   = spm_read_vols(Vgm) > 0;
gmIdx = find(Ygm);                  % linear indices of GM voxels
nGM   = numel(gmIdx);
nSubs = numel(conImages);

% Per-subject validity restricted to GM voxels: [nGM x nSubs] logical
validGM = false(nGM, nSubs);
for i = 1:nSubs
    fname = conImages{i};
    if strcmp(fname(end-1:end), ',1'); fname = fname(1:end-2); end
    Y = spm_read_vols(spm_vol(fname));
    v = Y(gmIdx);
    validGM(:, i) = ~isnan(v) & v ~= 0;
end

coverageFrac = sum(validGM, 2) / nSubs;        % fraction of subjects valid, per GM voxel
lowCovGM     = coverageFrac < minCoverage;     % GM voxels below the coverage threshold
nLowCov      = sum(lowCovGM);

missingGM       = sum(~validGM, 1)';                  % per subject: GM voxels missing
missingLowCov   = sum(~validGM(lowCovGM, :), 1)';     % per subject: within low-coverage set

[~, ord] = sort(missingGM, 'descend');

fprintf('\n  --- Coverage report: %s ---\n', conName);
fprintf('  GM voxels: %d | below %.0f%% coverage: %d\n', nGM, minCoverage * 100, nLowCov);
fprintf('  %-14s  %12s  %8s  %14s\n', 'subject', 'missing_GM', 'pctGM', 'missing_lowcov');
for r = 1:nSubs
    i = ord(r);
    fprintf('  %-14s  %12d  %7.2f%%  %14d\n', conLabels{i}, ...
        missingGM(i), 100 * missingGM(i) / nGM, missingLowCov(i));
end

T = table(conLabels(:), missingGM, 100 * missingGM / nGM, missingLowCov, ...
    'VariableNames', {'subject','missing_gm_voxels','pct_gm_missing','missing_in_lowcov'});
csvPath = fullfile(outDir, sprintf('coverage_report_%s.csv', conName));
writetable(T, csvPath);
fprintf('  Coverage report saved: %s\n', csvPath);
end  % report_coverage

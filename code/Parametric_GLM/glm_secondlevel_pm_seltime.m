function glm_secondlevel_pm_seltime(bidsPath)
% GLM_SECONDLEVEL_PM_SELTIME  Group analysis of the same-trial selection-time PM GLM.
%
% For each contrast defined by glm_firstlevel_pm_seltime.m, collects the
% corresponding wcon_XXXX.nii from every subject and runs a one-sample t-test.
%
% Contrasts are matched BY NAME, not by index. That matters more here than in
% the other second-level scripts: glm_firstlevel_pm_seltime.m drops a condition's
% modulator when that condition has fewer than MIN_PM_TRIALS trials or zero
% variance in selection time, so subjects genuinely differ in which contrasts
% exist and in what order. Indexing by position would silently mix contrasts.
%
% -------------------------------------------------------------------------
% CONTRASTS
% -------------------------------------------------------------------------
% Unmodulated trial type (the main effects, for reference):
%   UPDATE_gt_NOUPDATE            / reverse
%   UPDATE_gt_POST_SWAP           / reverse
%
% Selection-time slope within a condition, tested against zero:
%   UPDATE_pmod_gt_zero           / reverse
%   NOUPDATE_pmod_gt_zero         / reverse
%   POST_SWAP_pmod_gt_zero        / reverse
%
% Difference in slope between conditions — the primary question:
%   UPDATE_gt_NOUPDATE_pmod       / reverse
%   UPDATE_gt_POST_SWAP_pmod      / reverse
%
% -------------------------------------------------------------------------
% PREREQUISITE — NORMALISATION
% -------------------------------------------------------------------------
% glm_firstlevel_pm_seltime.m runs on ra*_bold.nii, i.e. native space. Its
% con_*.nii images must be warped to MNI before any group analysis:
%
%   normalise_contrasts(subNum, bidsPath, {'pm_seltime'})
%
% for every subject. That writes wcon_*.nii alongside the originals. This
% script reads only wcon_*.nii and reports any subject missing them, rather
% than falling back to native con_*.nii — averaging native-space images across
% subjects would be meaningless but would run without error.
%
% -------------------------------------------------------------------------
% INTERPRETING THE SLOPE-DIFFERENCE CONTRASTS
% -------------------------------------------------------------------------
% A significant UPDATE_gt_NOUPDATE_pmod means the regression of BOLD on
% selection time is steeper in UPDATE trials. It does NOT by itself mean
% UPDATE trials are more sensitive to search difficulty, because the two
% conditions' selection times span different ranges and a slope fitted over a
% different range of the modulator is not directly comparable. Read the
% per-condition ranges the first level prints, and report the two
% *_pmod_gt_zero results alongside the difference.
%
% Usage:
%   glm_secondlevel_pm_seltime('/data/projects/mega')
%
% Output:
%   derivatives/secondlevel/pm_seltime/<contrast_name>/SPM.mat + spmT
%
% Daniel Janko, 2026

if nargin < 1 || isempty(bidsPath)
    error('bidsPath is required.');
end

spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

ANALYSIS = 'pm_seltime';

CONTRAST_NAMES = {
    % --- unmodulated trial type ---
    'UPDATE_gt_NOUPDATE'
    'NOUPDATE_gt_UPDATE'
    'UPDATE_gt_POST_SWAP'
    'POST_SWAP_gt_UPDATE'
    % --- slope vs zero, within condition ---
    'UPDATE_pmod_gt_zero'
    'zero_gt_UPDATE_pmod'
    'NOUPDATE_pmod_gt_zero'
    'zero_gt_NOUPDATE_pmod'
    'POST_SWAP_pmod_gt_zero'
    'zero_gt_POST_SWAP_pmod'
    % --- slope differences ---
    'UPDATE_gt_NOUPDATE_pmod'
    'NOUPDATE_gt_UPDATE_pmod'
    'UPDATE_gt_POST_SWAP_pmod'
    'POST_SWAP_gt_UPDATE_pmod'
};

MIN_SUBJECTS = 3;

%% -------------------------------------------------------------------------
%  Find subjects
%% -------------------------------------------------------------------------

hits = dir(fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', 'sub-*', ANALYSIS, 'SPM.mat'));
if isempty(hits)
    error(['No first-level SPM.mat files found under\n  %s\n' ...
           'Run glm_firstlevel_pm_seltime.m first.'], ...
           fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', 'sub-*', ANALYSIS));
end

subSPMs = fullfile({hits.folder}, {hits.name});
nSubs   = numel(subSPMs);
fprintf('=== Second level: %s ===\n', ANALYSIS);
fprintf('Found %d subjects.\n\n', nSubs);

%% -------------------------------------------------------------------------
%  Pre-flight 1: has normalisation been run?
%% -------------------------------------------------------------------------
% Checked up front so a missing normalisation step is reported once and
% clearly, rather than as a wall of per-contrast warnings.

nNoWcon = 0;
missingNorm = {};
for s = 1:nSubs
    subDir = fileparts(subSPMs{s});
    if isempty(dir(fullfile(subDir, 'wcon_*.nii')))
        nNoWcon = nNoWcon + 1;
        [~, subLabel] = fileparts(fileparts(subDir));
        missingNorm{end+1} = subLabel; %#ok<AGROW>
    end
end
if nNoWcon > 0
    fprintf('%d of %d subjects have no wcon_*.nii images:\n  %s\n\n', ...
        nNoWcon, nSubs, strjoin(missingNorm, ', '));
    if nNoWcon == nSubs
        error(['No subject has normalised contrast images.\n' ...
               'This first level runs in native space; run\n' ...
               '  normalise_contrasts(subNum, bidsPath, {''%s''})\n' ...
               'for each subject before the group analysis.'], ANALYSIS);
    end
end

%% -------------------------------------------------------------------------
%  Pre-flight 2: which subjects are missing modulators?
%% -------------------------------------------------------------------------
% Specific to this analysis. A subject whose UPDATE condition had too few
% trials, or no variance in selection time, has no UPDATE pmod columns and
% therefore no pmod contrasts at all. That is a first-level modelling
% decision, not a normalisation failure, and it is worth seeing before the
% group results rather than inferring it from uneven n afterwards.

pmodConds = {'UPDATE', 'NOUPDATE', 'POST_SWAP'};
noPmod = repmat({{}}, 1, numel(pmodConds));

for s = 1:nSubs
    [~, subLabel] = fileparts(fileparts(fileparts(subSPMs{s})));
    tmp = load(subSPMs{s}, 'SPM');
    if ~isfield(tmp.SPM, 'xCon') || isempty(tmp.SPM.xCon); continue; end
    conNames = {tmp.SPM.xCon.name};
    for k = 1:numel(pmodConds)
        if ~any(strcmp(conNames, sprintf('%s_pmod_gt_zero', pmodConds{k})))
            noPmod{k}{end+1} = subLabel; %#ok<AGROW>
        end
    end
end

if any(~cellfun(@isempty, noPmod))
    fprintf('--- Subjects with no selection-time modulator ---\n');
    for k = 1:numel(pmodConds)
        if isempty(noPmod{k}); continue; end
        fprintf('  %-10s %d subject(s): %s\n', pmodConds{k}, ...
            numel(noPmod{k}), strjoin(noPmod{k}, ', '));
    end
    fprintf(['  (too few trials or zero variance in selection time; see the\n' ...
             '   first-level log for the per-condition trial counts)\n\n']);
end

%% -------------------------------------------------------------------------
%  One-sample t-test per contrast
%% -------------------------------------------------------------------------

% Group grey-matter mask (make_group_gm_mask.m)
gmMask = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', 'masks', 'group_gm_mask_thr50.nii');
assert(exist(gmMask, 'file') == 2, ...
    'Group GM mask not found: %s\nRun make_group_gm_mask first.', gmMask);

summary = cell(0, 3);

for c = 1:numel(CONTRAST_NAMES)
    cName  = CONTRAST_NAMES{c};
    outDir = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', ANALYSIS, cName);
    if ~exist(outDir, 'dir'); mkdir(outDir); end

    fprintf('=== %s ===\n', cName);

    conImages = {};
    skipped   = {};

    for s = 1:nSubs
        spmFile = subSPMs{s};
        subDir  = fileparts(spmFile);
        [~, subLabel] = fileparts(fileparts(subDir));

        tmp = load(spmFile, 'SPM');
        if ~isfield(tmp.SPM, 'xCon') || isempty(tmp.SPM.xCon)
            warning('%s: no contrasts estimated - skipping.', subLabel);
            skipped{end+1} = subLabel; %#ok<AGROW>
            continue;
        end

        % Resolve the contrast index by NAME for this subject; see the header.
        conNames = {tmp.SPM.xCon.name};
        conIdx   = find(strcmp(conNames, cName), 1);

        if isempty(conIdx)
            skipped{end+1} = subLabel; %#ok<AGROW>
            continue;
        end

        conFile = fullfile(subDir, sprintf('wcon_%04d.nii', conIdx));
        if ~exist(conFile, 'file')
            warning('%s: %s missing (normalisation not run?) - skipping.', ...
                subLabel, sprintf('wcon_%04d.nii', conIdx));
            skipped{end+1} = subLabel; %#ok<AGROW>
            continue;
        end

        conImages{end+1} = conFile; %#ok<AGROW>
    end

    fprintf('  Subjects included: %d / %d\n', numel(conImages), nSubs);
    incLabels = regexp(conImages, 'sub-[^\\/]+', 'match', 'once');
    mega_subject_report(fullfile(outDir, 'subjects.tsv'), bidsPath, ...
        incLabels, skipped, repmat({'contrast missing, not estimable or not normalised'}, size(skipped)));
    if ~isempty(skipped)
        fprintf('  Skipped: %s\n', strjoin(skipped, ', '));
    end

    summary(end+1, :) = {cName, numel(conImages), strjoin(skipped, ' ')}; %#ok<AGROW>

    if numel(conImages) < MIN_SUBJECTS
        warning('Too few subjects (%d) for "%s" - skipping.', numel(conImages), cName);
        fprintf('\n');
        continue;
    end

    % --- Specify -----------------------------------------------------------
    spmMatFile = fullfile(outDir, 'SPM.mat');
    if exist(spmMatFile, 'file'); delete(spmMatFile); end

    clear specJob estJob conJob
    specJob{1}.spm.stats.factorial_design.dir            = {outDir};
    specJob{1}.spm.stats.factorial_design.des.t1.scans   = conImages(:);
    specJob{1}.spm.stats.factorial_design.cov            = ...
        struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    specJob{1}.spm.stats.factorial_design.multi_cov      = ...
        struct('files', {}, 'iCFI', {}, 'iCC', {});
    specJob{1}.spm.stats.factorial_design.masking.tm.tm_none     = 1;
    % Group grey-matter mask as the explicit analysis mask, as for every
    % other second-level univariate and parametric GLM (Methods).
    specJob{1}.spm.stats.factorial_design.masking.im             = 0;
    specJob{1}.spm.stats.factorial_design.masking.em             = {gmMask};
    specJob{1}.spm.stats.factorial_design.globalc.g_omit         = 1;
    specJob{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    specJob{1}.spm.stats.factorial_design.globalm.glonorm        = 1;
    spm_jobman('run', specJob);

    % --- Estimate ----------------------------------------------------------
    estJob{1}.spm.stats.fmri_est.spmmat           = {spmMatFile};
    estJob{1}.spm.stats.fmri_est.write_residuals  = 0;
    estJob{1}.spm.stats.fmri_est.method.Classical = 1;
    spm_jobman('run', estJob);

    % --- Contrast ----------------------------------------------------------
    conJob{1}.spm.stats.con.spmmat  = {spmMatFile};
    conJob{1}.spm.stats.con.consess = {
        struct('tcon', struct('name', cName,           'convec',  1, 'sessrep', 'none'))
        struct('tcon', struct('name', ['neg_' cName],  'convec', -1, 'sessrep', 'none'))
    };
    conJob{1}.spm.stats.con.delete  = 1;
    spm_jobman('run', conJob);

    fprintf('  Saved: %s\n\n', outDir);
end

%% -------------------------------------------------------------------------
%  Summary
%% -------------------------------------------------------------------------

fprintf('\n--- Subjects per contrast ---\n');
fprintf('%-28s %5s  %s\n', 'Contrast', 'n', 'skipped');
for k = 1:size(summary, 1)
    fprintf('%-28s %5d  %s\n', summary{k, 1}, summary{k, 2}, summary{k, 3});
end

% Uneven n is expected here rather than exceptional: the unmodulated contrasts
% survive whenever the condition exists at all, while the pmod contrasts also
% require the modulator to have been estimable. The two families are therefore
% often estimated on different samples, which must be stated when reporting.
ns = cell2mat(summary(:, 2));
if numel(unique(ns)) > 1
    fprintf(['\nNOTE: n differs across contrasts (%d to %d). The unmodulated and\n' ...
             'modulated contrasts are not estimated on the same sample - a subject\n' ...
             'whose condition had too few trials for a modulator contributes to the\n' ...
             'former but not the latter. Report n per contrast.\n'], ...
             min(ns), max(ns));
end

fprintf('\nSecond-level complete.\n');
end

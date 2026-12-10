function glm_firstlevel_pm_seltime(subNum, bidsPath, contrasts_only)
% GLM_FIRSTLEVEL_PM_SELTIME  Trial type modulated by same-trial selection time.
%
% -------------------------------------------------------------------------
% CONDITIONS  (swap runs, onsets at flip_time, correct trials only)
% -------------------------------------------------------------------------
%   UPDATE      swap_occurred == 1        + pmod SelTime
%   NOUPDATE                              + pmod SelTime
%   POST_SWAP                             + pmod SelTime
%   INCORRECT   any trial type, no pmod   (nuisance)
%
%   Training runs:
%   FEEDBACK_TRAIN                        (nuisance, no pmod)
%
% The modulator is selection_time on the SAME trial. That distinguishes this
% analysis from pm_postswap and pm_postswap_rt in glm_firstlevel_parametric.m,
% which modulate the swap trial by the FOLLOWING trial's timing. Here every
% condition carries its own modulator, so the slopes can be compared directly
% between trial types.
%
% WHY SELECTION TIME
% response_time and selection_time are near-uncorrelated in these data
% (r = -.05) and measure different things: time to first click versus the
% whole search. Selection time is the stronger behavioural predictor of
% accuracy (paired t(33) = 3.47 against 0.53 for response time), yet it is
% not used as a same-trial modulator anywhere else in the pipeline.
%
% -------------------------------------------------------------------------
% CONTRASTS
% -------------------------------------------------------------------------
% Base regressors, unmodulated:
%   UPDATE_gt_NOUPDATE            / reverse
%   UPDATE_gt_POST_SWAP           / reverse
%
% Modulation, i.e. the selection-time SLOPE within each condition:
%   UPDATE_pmod_gt_zero           / reverse
%   NOUPDATE_pmod_gt_zero         / reverse
%   POST_SWAP_pmod_gt_zero        / reverse
%
% Difference in slope between conditions — what you asked for:
%   UPDATE_gt_NOUPDATE_pmod       / reverse
%   UPDATE_gt_POST_SWAP_pmod      / reverse
%
% Named "_gt_zero" rather than "_gt_baseline" because weighting a pmod column
% alone tests its slope against zero; the implicit baseline plays no part once
% SPM has mean-centred the modulator. glm_firstlevel_parametric.m uses both
% namings for the same thing, which invites misreading.
%
% -------------------------------------------------------------------------
% INTERPRETING A SLOPE DIFFERENCE
% -------------------------------------------------------------------------
% The conditions have different selection-time distributions, so their
% modulators span different ranges, and comparing slopes fitted over
% different ranges is fragile. The per-condition slopes are therefore
% reported separately as well as their difference, and the observed range per
% condition is printed for every run so the mismatch is visible.
%
% Images: ra*_bold.nii, realigned, slice-time corrected, native, unsmoothed.
% Modulator: column selection_time of the cleaned trial table (load_trials).
%
% Usage:
%   glm_firstlevel_pm_seltime(subNum, bidsPath)
%   glm_firstlevel_pm_seltime(subNum, bidsPath, true)   % contrasts only
%
% Daniel Janko, 2026

% Ensure SPM12 is initialised

if nargin < 3 || isempty(contrasts_only); contrasts_only = false; end

MIN_PM_TRIALS = 4;     % below this a condition is modelled without a pmod

spm('defaults','fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
TR      = 2.0;
trainingRuns = [1, 4];

%% ── Functional runs ──────────────────────────────────────────────────────
funcFiles = dir(fullfile(prepDir, 'sra*_bold.nii'));
if isempty(funcFiles)
    error(['No sra*_bold.nii in %s.\nThis analysis runs on realigned, ' ...
           'slice-time-corrected native-space images.'], prepDir);
end
[~, sortIdx] = sort({funcFiles.name});
funcFiles = funcFiles(sortIdx);
nRuns = numel(funcFiles);

rpFiles = dir(fullfile(prepDir, 'rp_a*_bold.txt'));
[~, rpSort] = sort({rpFiles.name});
rpFiles = rpFiles(rpSort);
if numel(rpFiles) ~= nRuns
    warning('Expected %d motion files, found %d.', nRuns, numel(rpFiles));
end

%% ── Events and the selection-time column ─────────────────────────────────
fprintf('Loading events for %s (%d runs)...\n', subLabel, nRuns);

allEvents = cell(nRuns,1); allScans = cell(nRuns,1);
allMotion = cell(nRuns,1); allRunTypes = cell(nRuns,1); allSelTime = cell(nRuns,1);

for r = 1:nRuns
    funcPath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    V = spm_vol(funcPath); nVols = numel(V);
    scans = cell(nVols,1);
    for v = 1:nVols; scans{v} = sprintf('%s,%d', funcPath, v); end
    allScans{r} = scans;

    tok = regexp(funcFiles(r).name, 'run-(\d+)', 'tokens');
    if isempty(tok); error('Cannot extract run number from %s', funcFiles(r).name); end
    runNum = str2double(tok{1}{1});
    if ismember(runNum, trainingRuns); runType = 'training'; else; runType = 'swap'; end
    allRunTypes{r} = runType;

    % Events and selection time from the cleaned trial table
    % (derivatives/trials/<sub>/), column selection_time
    allEvents{r} = load_trials(bidsPath, subLabel, runNum);
    nT = allEvents{r}.n_trials;
    fprintf('  Run %02d (%s): %d trials\n', runNum, runType, nT);

    if strcmp(runType, 'swap')
        v = allEvents{r}.selection_time;
        v(v <= 0) = NaN;   % non-positive = missing/aborted, not a real time
        allSelTime{r} = v;
    else
        allSelTime{r} = nan(nT,1);
    end

    if r <= numel(rpFiles)
        allMotion{r} = load(fullfile(rpFiles(r).folder, rpFiles(r).name));
    end
end

%% ── GLM specification ────────────────────────────────────────────────────
aType  = 'pm_seltime';
outDir = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', subLabel, aType);
if ~exist(outDir,'dir'); mkdir(outDir); end

fprintf('\n=== %s GLM for %s ===\n', upper(aType), subLabel);

glmSpec.dir              = {outDir};
glmSpec.timing.units     = 'secs';
glmSpec.timing.RT        = TR;
glmSpec.bases.hrf.derivs = [1 1];
glmSpec.volt             = 1;
glmSpec.global           = 'None';
glmSpec.mthresh          = 0.8;
glmSpec.mask             = {''};
glmSpec.cvi              = 'AR(1)';
glmSpec.fact             = struct('name', {}, 'levels', {});
glmSpec.sess             = struct();

for r = 1:nRuns
    glmSpec.sess(r).scans     = allScans{r};
    glmSpec.sess(r).hpf       = 128;
    glmSpec.sess(r).multi     = {''};
    glmSpec.sess(r).multi_reg = {''};

    glmSpec.sess(r).cond = build_pm_seltime_conditions( ...
        allEvents{r}, allSelTime{r}, allRunTypes{r}, MIN_PM_TRIALS);

    if ~isempty(allMotion{r})
        for mp = 1:6
            glmSpec.sess(r).regress(mp).name = sprintf('motion_%d', mp);
            glmSpec.sess(r).regress(mp).val  = allMotion{r}(:, mp);
        end
    else
        glmSpec.sess(r).regress = struct('name', {}, 'val', {});
    end
end

spmMatFile = fullfile(outDir, 'SPM.mat');

if contrasts_only
    if ~exist(spmMatFile,'file')
        error('contrasts_only=true but no SPM.mat at %s.', outDir);
    end
    fprintf('contrasts_only: skipping specification and estimation.\n');
else
    fprintf('Specifying GLM...\n');
    if exist(spmMatFile,'file'); delete(spmMatFile); end
    specJob = {};
    specJob{1}.spm.stats.fmri_spec = glmSpec;
    spm_jobman('run', specJob);

    fprintf('Estimating GLM...\n');
    estJob = {};
    estJob{1}.spm.stats.fmri_est.spmmat           = {spmMatFile};
    estJob{1}.spm.stats.fmri_est.write_residuals  = 0;
    estJob{1}.spm.stats.fmri_est.method.Classical = 1;
    spm_jobman('run', estJob);
end

%% ── Contrasts ────────────────────────────────────────────────────────────
tmp = load(spmMatFile, 'SPM');
contrasts = define_pm_seltime_contrasts(tmp.SPM);
if isempty(contrasts)
    fprintf('No estimable contrasts.\n'); return;
end

conJob = {};
conJob{1}.spm.stats.con.spmmat  = {spmMatFile};
conJob{1}.spm.stats.con.consess = contrasts;
conJob{1}.spm.stats.con.delete  = 1;
spm_jobman('run', conJob);

fprintf('\nDone: %s\n', outDir);
end


%% =========================================================================
%  Condition builder
%% =========================================================================
function cond = build_pm_seltime_conditions(events, selTime, runType, minPM)

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = zeros(nT,1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

correct = events.accuracy == 1;
hasST   = ~isnan(selTime(:));
types   = {'UPDATE','NOUPDATE','POST_SWAP'};

usedMask = false(numel(correct),1);

for t = 1:numel(types)
    mask = strcmp(events.trial_type, types{t}) & correct & hasST;
    n = sum(mask);
    if n == 0
        fprintf('  %-12s 0 events - omitted this run\n', types{t});
        continue;
    end
    usedMask = usedMask | mask;

    st = selTime(mask);

    cond(end+1).name   = types{t};              %#ok<AGROW>
    cond(end).onset    = events.flip_time(mask);
    cond(end).duration = zeros(n,1);
    cond(end).tmod     = 0;
    cond(end).orth     = 1;

    % A modulator with no variance mean-centres to a zero column, which makes
    % the design rank deficient; too few trials makes the slope meaningless.
    if n >= minPM && std(st) > 0
        cond(end).pmod(1).name  = 'SelTime';
        cond(end).pmod(1).param = st;
        cond(end).pmod(1).poly  = 1;
        fprintf('  %-12s %3d events | SelTime %.2f-%.2f s (mean %.2f, SD %.2f)\n', ...
            types{t}, n, min(st), max(st), mean(st), std(st));
    else
        cond(end).pmod = emptyPmod;
        fprintf('  %-12s %3d events | NO pmod (n < %d or zero variance)\n', ...
            types{t}, n, minPM);
    end
end

% Everything else: incorrect trials, and any trial without a selection time.
% Modelled as nuisance so it stays out of the implicit baseline.
otherMask = ~usedMask;
nO = sum(otherMask);
if nO > 0
    cond(end+1).name   = 'OTHER_TRIALS';        %#ok<AGROW>
    cond(end).onset    = events.flip_time(otherMask);
    cond(end).duration = zeros(nO,1);
    cond(end).tmod     = 0;
    cond(end).pmod     = emptyPmod;
    cond(end).orth     = 1;
    fprintf('  %-12s %3d events (nuisance)\n', 'OTHER_TRIALS', nO);
end
end


%% =========================================================================
%  Contrast builder
%% =========================================================================
function contrasts = define_pm_seltime_contrasts(SPM)
% Columns are located by condition NAME, so a run where a condition had too
% few trials for a pmod does not shift anything downstream.

nBf   = 3;
nCols = size(SPM.xX.X, 2);

base = struct('UPDATE', [], 'NOUPDATE', [], 'POST_SWAP', []);
pmod = base;

for r = 1:numel(SPM.Sess)
    colOffset  = SPM.Sess(r).col(1) - 1;
    withinSess = 0;
    for k = 1:numel(SPM.Sess(r).U)
        condName  = SPM.Sess(r).U(k).name{1};
        nNames    = numel(SPM.Sess(r).U(k).name);
        nColsCond = nBf * nNames;

        baseCanon = colOffset + withinSess + 1;
        pmodCanon = colOffset + withinSess + nBf + 1;

        if isfield(base, condName)
            base.(condName)(end+1) = baseCanon;
            if nNames >= 2
                pmod.(condName)(end+1) = pmodCanon;
            end
        end
        withinSess = withinSess + nColsCond;
    end
end

fn = fieldnames(base);
fprintf('\nColumns found:\n');
for k = 1:numel(fn)
    fprintf('  %-10s base %-18s pmod %s\n', fn{k}, ...
        mat2str(base.(fn{k})), mat2str(pmod.(fn{k})));
end

mk = @(pos, neg) mk_con_local(nCols, pos, neg);
contrasts = {};

% --- Unmodulated trial-type contrasts ------------------------------------
if ~isempty(base.UPDATE) && ~isempty(base.NOUPDATE)
    c = mk(base.UPDATE, base.NOUPDATE);
    contrasts{end+1} = tcon_local('UPDATE_gt_NOUPDATE',  c);
    contrasts{end+1} = tcon_local('NOUPDATE_gt_UPDATE', -c);
end
if ~isempty(base.UPDATE) && ~isempty(base.POST_SWAP)
    c = mk(base.UPDATE, base.POST_SWAP);
    contrasts{end+1} = tcon_local('UPDATE_gt_POST_SWAP',  c);
    contrasts{end+1} = tcon_local('POST_SWAP_gt_UPDATE', -c);
end

% --- Selection-time slope within each condition, against zero -------------
for k = 1:numel(fn)
    if isempty(pmod.(fn{k})); continue; end
    c = mk(pmod.(fn{k}), []);
    contrasts{end+1} = tcon_local(sprintf('%s_pmod_gt_zero', fn{k}),  c);
    contrasts{end+1} = tcon_local(sprintf('zero_gt_%s_pmod', fn{k}), -c);
end

% --- Slope DIFFERENCES: the requested comparisons -------------------------
if ~isempty(pmod.UPDATE) && ~isempty(pmod.NOUPDATE)
    c = mk(pmod.UPDATE, pmod.NOUPDATE);
    contrasts{end+1} = tcon_local('UPDATE_gt_NOUPDATE_pmod',  c);
    contrasts{end+1} = tcon_local('NOUPDATE_gt_UPDATE_pmod', -c);
end
if ~isempty(pmod.UPDATE) && ~isempty(pmod.POST_SWAP)
    c = mk(pmod.UPDATE, pmod.POST_SWAP);
    contrasts{end+1} = tcon_local('UPDATE_gt_POST_SWAP_pmod',  c);
    contrasts{end+1} = tcon_local('POST_SWAP_gt_UPDATE_pmod', -c);
end

if isempty(contrasts)
    warning('No condition columns found - no contrasts written.');
end
end


%% =========================================================================
function cv = mk_con_local(nCols, posIdx, negIdx)
cv = zeros(1, nCols);
if ~isempty(posIdx); cv(posIdx) =  1 / numel(posIdx); end
if ~isempty(negIdx); cv(negIdx) = -1 / numel(negIdx); end
end

%% =========================================================================
function e = tcon_local(name, convec)
e.tcon.name    = name;
e.tcon.convec  = convec;
e.tcon.sessrep = 'none';
end

function glm_firstlevel_univariate_train(subNum, bidsPath, analysisType, varargin)
% GLM_FIRSTLEVEL_UNIVARIATE  First-level GLM for univariate analyses.
%
% Estimates a condition-level GLM (UPDATE vs NoUPDATE) for:
%   - Prereg1 H1: whole-brain UPDATE > NoUPDATE (cue onset regressors)
%   - Prereg2 H1: RS (repetition suppression) analysis on feedback onsets
%   - Success split: UPDATE_success vs UPDATE_fail (feedback onsets)
%
% Both analyses model the SAME data but with different event timing.
% Prereg1 H1 models cue onsets; Prereg2 H1 models feedback onsets.
%
% Design regressors per run:
%   Prereg1 H1 (analysisType = 'cue'):
%     1. TRAIN      — cue onset, training phase
%     2. UPDATE     — cue onset, swap trials  (UPDATE required)
%     3. NoUPDATE   — cue onset, regular trials (no swap)
%     4. POST_SWAP  — cue onset, post-swap confirmation trial
%     [motion × 6]
%
%   Prereg2 H1 (analysisType = 'feedback'):
%     1. FEEDBACK_UPDATE    — feedback onset, swap trials (new location, 1st encounter)
%     2. FEEDBACK_POST_SWAP — feedback onset, immediate next trial after swap (2nd encounter)
%     3. FEEDBACK_NOUPDATE  — feedback onset, never-swapped trials (nuisance)
%     4. FEEDBACK_TRAIN     — feedback onset, training phase (nuisance)
%     RS contrast: FEEDBACK_UPDATE > FEEDBACK_POST_SWAP
%     [motion × 6]
%
%   Success split (analysisType = 'success'):
%     Feedback-onset GLM splitting UPDATE trials into successful vs failed
%     memory consolidation. Trial t is classified as:
%
%     UPDATE_success: (1) correct at t (UPDATE, swap_occurred), AND
%                     (2) correct at t+1 (POST_SWAP), AND
%                     (3) the next UPDATE or NOUPDATE trial in the same run
%                         whose item_code matches item_code(t) is also correct.
%
%     UPDATE_fail:    correct at t, but condition (2) or (3) fails.
%
%     Trials where condition (3) cannot be evaluated (no future re-encounter
%     with the same item in the run) are excluded from both groups.
%
%     Conditions:
%       1. UPDATE_success  — feedback onset
%       2. UPDATE_fail     — feedback onset
%       3. POST_SWAP       — nuisance, correct trials, feedback onset
%       4. NOUPDATE        — comparison, correct trials, feedback onset
%       5. FEEDBACK_TRAIN  — nuisance, training, feedback onset
%       6. INCORRECT       — nuisance, all incorrect, feedback onset
%
%     item_code (row 3 of swap TSVs) is used to identify the re-encounter.
%
%     Contrasts (6):
%       UPDATE_success_gt_UPDATE_fail
%       UPDATE_fail_gt_UPDATE_success
%       UPDATE_success_gt_NOUPDATE
%       NOUPDATE_gt_UPDATE_success
%       UPDATE_fail_gt_NOUPDATE
%       NOUPDATE_gt_UPDATE_fail
%     [motion × 6]
%
% HRF flexibility is addressed by including the temporal and dispersion
% derivatives of the canonical HRF (Summerfield et al., 2006), giving
% 3 basis functions per regressor.
%
%   Training (analysisType = 'training'):
%     Same feedback-onset design matrix as 'feedback' above, but only the
%     four training comparisons are estimated. Output goes to its own
%     .../training/ folder, leaving the feedback GLM untouched.
%
%     Contrasts (4):
%       1. Train_gt_NoUpdate_feedback
%       2. NoUpdate_gt_Train_feedback
%       3. Train_gt_Update_feedback
%       4. Update_gt_Train_feedback
%
%     NOTE: these are cross-session contrasts. FEEDBACK_TRAIN occurs only in
%     training runs (1, 4) and UPDATE/NOUPDATE only in swap runs (2,3,5,6),
%     so the comparison is confounded with run and with anything differing
%     between sessions (drift, head position, arousal, time on task).
%
% Usage (cluster):
%   glm_firstlevel_univariate_train(subNum, bidsPath)              % cue + feedback
%   glm_firstlevel_univariate_train(subNum, bidsPath, 'cue')       % prereg1 H1 only
%   glm_firstlevel_univariate_train(subNum, bidsPath, 'feedback')  % prereg2 H1 only
%   glm_firstlevel_univariate_train(subNum, bidsPath, 'success')   % success-split GLM
%   glm_firstlevel_univariate_train(subNum, bidsPath, 'training')  % training contrasts only
%
% Inputs:
%   subNum       - subject number (integer)
%   bidsPath     - BIDS root directory (string)
%   analysisType - 'cue' | 'feedback' | 'success' | 'accuracy' | 'training' | 'both'
%                  (default: 'both')
%
% Optional name-value pairs:
%   'funcPattern'  - glob for the functional input, relative to
%                    derivatives/preprocessing/<sub>/  (default: 'sra*_bold.nii')
%
%                    'sra*_bold.nii'  smoothed native space (2 mm FWHM, from
%                                     smooth_individual.m) — DEFAULT
%                    'ra*_bold.nii'   unsmoothed native space
%
%                    Native space throughout, so the explicit brain mask and
%                    any ROI masks stay on the same grid. Do NOT point this at
%                    w*/dwra* files: those are normalised, and dwra* are also
%                    band-pass filtered and confound-regressed, which removes
%                    variance the task regressors need.
%
%   'explicitMask' - true  : build a brain mask from this subject's c1/c2/c3
%                            segmentations and use it, disabling implicit
%                            masking entirely (default)
%                    '<path>' : use the mask at this path
%                    false : no explicit mask; implicit masking applies
%
%                    RECOMMENDED. SPM's implicit rule keeps a voxel only if it
%                    exceeds mthresh x the global mean in EVERY volume of EVERY
%                    run. Voxels near that line — orbitofrontal and inferior
%                    temporal cortex at 7T — pass in most volumes and fail in a
%                    few, and one failure across ~1200 volumes removes them.
%                    An anatomical mask makes low-signal voxels noisy rather
%                    than absent, and is built identically for every subject.
%
%   'mthresh'    - implicit masking threshold, as a proportion of the global
%                  mean (default: 0.2; SPM's own default is 0.8). Ignored when
%                  an explicit mask is supplied, since SPM would otherwise
%                  apply both and reinstate the per-volume rule.
%
% Dependencies: SPM12.
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Setup
%% -------------------------------------------------------------------------

% Ensure SPM12 is initialised

if nargin < 3 || isempty(analysisType)
    analysisType = 'both';
end

%% ── Options ──────────────────────────────────────────────────────────────────
q = inputParser;
addParameter(q, 'mthresh',      0.2,  @isnumeric);
addParameter(q, 'explicitMask',  true,  @(x) islogical(x)||ischar(x)||isstring(x));
addParameter(q, 'allowFallback', false, @islogical);
addParameter(q, 'funcPattern',   'sra*_bold.nii', @ischar);
parse(q, varargin{:});
opt = q.Results;

% MASKING THRESHOLD
%   SPM's default of 0.8 keeps a voxel only if it exceeds 0.8 x the global mean
%   in EVERY volume of EVERY run. The analysis mask is therefore the
%   intersection across all runs, and a single bad volume — or a run whose
%   coverage differs slightly — removes those voxels from the whole analysis.
%
%   With prospective motion correction the field of view follows the head, so
%   runs acquired after the participant repositions cover slightly different
%   anatomy. Intersecting them at 0.8 produces the cropped, non-anatomical
%   masks seen in some subjects, even though every input image looks fine on
%   its own.
%
%   Lowering the threshold only trades one failure mode for another: voxels
%   whose signal sits near the line — orbitofrontal and inferior temporal
%   cortex, where 7T EPI signal is low — pass in most volumes and fail in a
%   few, and one failure across ~1200 volumes is enough to remove them. Push
%   the threshold lower still and noise starts being admitted instead.
%
%   'explicitMask' is the robust answer: define the brain anatomically and
%   disable implicit masking. Betas in low-signal voxels are then noisy rather
%   than absent, and the mask is constructed identically for every subject,
%   which matters when the group analysis intersects them.
fprintf('Masking threshold (mthresh): %g\n', opt.mthresh);

if ~ismember(analysisType, {'cue', 'feedback', 'success', 'accuracy', 'training', 'both'})
    error(['analysisType must be ''cue'', ''feedback'', ''success'', ''accuracy'', ' ...
           '''training'', or ''both''.']);
end

if strcmp(analysisType, 'both')
    analysisTypes = {'cue', 'feedback'};   % 'success' run separately on request
else
    analysisTypes = {analysisType};
end

% Ensure the utils directory is on the path (needed for load_trials).
% addpath in run_pipeline uses mfilename('fullpath') which can fail on some
% cluster schedulers that change the working directory before launch.
thisDir  = fileparts(mfilename('fullpath'));          % .../scripts/firstlevel
utilsDir = fullfile(thisDir, '..', 'utils');
if exist(utilsDir, 'dir')
    addpath(utilsDir);
end

if ~exist('spm', 'file')
    error('SPM12 not found.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);   % suppress GUI dialogs on headless nodes

if isnumeric(subNum); subLabel = sprintf('sub-%02d', subNum); else; subLabel = ['sub-' char(subNum)]; end
prepDir  = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);

% Acquisition parameters
TR = 2.0;    % seconds

%% ── Explicit analysis mask ───────────────────────────────────────────────────
% true          build one from this subject's c1/c2/c3 segmentations
% '<path.nii>'  use the mask at that path
% false         no explicit mask; implicit masking at mthresh applies
explicitMaskFile = '';
if ischar(opt.explicitMask) || isstring(opt.explicitMask)
    explicitMaskFile = char(opt.explicitMask);
    assert(exist(explicitMaskFile, 'file') == 2, ...
        'Explicit mask not found: %s', explicitMaskFile);
elseif opt.explicitMask
    thisDirU = fileparts(mfilename('fullpath'));
    addpath(fullfile(thisDirU, '..', 'utils'));
    try
        explicitMaskFile = make_subject_brainmask(bidsPath, subLabel);
    catch ME
        % Falling back silently would mask THIS subject by a different rule
        % from everyone else, and the group analysis intersects those masks.
        % Stop instead, unless the fallback was explicitly requested.
        if opt.allowFallback
            warning(['Could not build a brain mask for %s (%s).\n' ...
                     'FALLING BACK to implicit masking at mthresh = %g — this ' ...
                     'subject is now masked differently from the rest of the ' ...
                     'sample. Record it, or exclude the subject.'], ...
                     subLabel, ME.message, opt.mthresh);
            explicitMaskFile = '';
        else
            error(['Could not build a brain mask for %s:\n  %s\n\n' ...
                   'Refusing to continue: falling back to implicit masking would ' ...
                   'give this subject a mask built by a different rule from the ' ...
                   'rest of the sample.\n' ...
                   'Either run segment_t1w for this subject, or pass ' ...
                   '''allowFallback'', true to accept the inconsistency.'], ...
                   subLabel, ME.message);
        end
    end
end

if ~isempty(explicitMaskFile)
    % With an explicit mask the implicit threshold must be disabled, otherwise
    % SPM applies BOTH and the per-volume rule reinstates the problem.
    mthreshUsed = -Inf;
    fprintf('Explicit mask: %s\n', explicitMaskFile);
    fprintf('Implicit masking disabled (mthresh = -Inf)\n');
else
    mthreshUsed = opt.mthresh;
    fprintf('No explicit mask; implicit masking at mthresh = %g\n', mthreshUsed);
end

%% -------------------------------------------------------------------------
%  Discover functional runs (shared across both analysis types)
%% -------------------------------------------------------------------------

% Primary input: SMOOTHED native-space functionals, written by
% smooth_individual.m (2 mm FWHM) from the mean-functional-registered ra*
% files. Still native space — no normalisation — so ROI masks and the explicit
% brain mask remain on the same grid.
funcFiles = dir(fullfile(prepDir, opt.funcPattern));
if isempty(funcFiles)
    error(['No functional files matching %s in %s.\n' ...
           'Run smooth_individual.m first, or pass ''funcPattern'', ''ra*_bold.nii'' ' ...
           'to use the unsmoothed data.'], opt.funcPattern, prepDir);
end
fprintf('Functional input: %s (%d file(s))\n', opt.funcPattern, numel(funcFiles));
[~, sortIdx] = sort({funcFiles.name});
funcFiles    = funcFiles(sortIdx);
nRuns        = numel(funcFiles);

rpFiles = dir(fullfile(prepDir, 'rp_a*_bold.txt'));
[~, rpSort] = sort({rpFiles.name});
rpFiles = rpFiles(rpSort);
if numel(rpFiles) ~= nRuns
    warning('Expected %d motion parameter files, found %d in %s.', nRuns, numel(rpFiles), prepDir);
end

%% -------------------------------------------------------------------------
%  Pre-load events and scan info for all runs (shared, done once)
%% -------------------------------------------------------------------------

fprintf('Loading events for %s (%d runs)...\n', subLabel, nRuns);
allEvents    = cell(nRuns, 1);
allScans     = cell(nRuns, 1);
allNVols     = zeros(nRuns, 1);
allMotion    = cell(nRuns, 1);
allRunNums   = zeros(nRuns, 1);
allRunTypes  = cell(nRuns, 1);   % 'training' | 'swap'
allItemCodes = cell(nRuns, 1);   % item_code (row 3 of TSV), used by 'success' analysis

% Only read item_code from disk when the success analysis is requested.
needItemCodes = any(strcmp(analysisTypes, 'success'));

for r = 1:nRuns
    funcPath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    V        = spm_vol(funcPath);
    nVols    = numel(V);
    allNVols(r) = nVols;

    scans = cell(nVols, 1);
    for v = 1:nVols
        scans{v} = sprintf('%s,%d', funcPath, v);
    end
    allScans{r} = scans;

    tok = regexp(funcFiles(r).name, 'run-(\d+)', 'tokens');
    if isempty(tok)
        error('Cannot extract run number from filename: %s', funcFiles(r).name);
    end
    runNum = str2double(tok{1}{1});
    allRunNums(r) = runNum;

    trainingRuns = [1, 4];
    if ismember(runNum, trainingRuns)
        runType = 'training';
    else
        runType = 'swap';
    end
    allRunTypes{r} = runType;

    % Events from the cleaned trial table (derivatives/trials/<sub>/)
    allEvents{r} = load_trials(bidsPath, subLabel, runNum);
    fprintf('  Run %02d (%s): %d trials\n', runNum, runType, allEvents{r}.n_trials);

    % Validate onsets; trim any trials that fall outside the scan window
    validate_onsets(allEvents{r}, nVols * TR, subLabel, runNum);
    allEvents{r} = trim_events_to_window(allEvents{r}, nVols * TR);

    % item_code — needed by the 'success' analysis to locate the next
    % re-encounter with the same item after a swap.
    nT = allEvents{r}.n_trials;
    if needItemCodes && strcmp(runType, 'swap')
        allItemCodes{r} = allEvents{r}.item_code;
    else
        allItemCodes{r} = nan(nT, 1);
    end

    % Motion regressors
    if r <= numel(rpFiles)
        rpPath = fullfile(rpFiles(r).folder, rpFiles(r).name);
        mp     = load(rpPath);
        if size(mp, 1) ~= nVols
            warning('Motion param rows (%d) ≠ volumes (%d) for run %d.', size(mp,1), nVols, r);
        end
        allMotion{r} = mp;
    end
end

%% -------------------------------------------------------------------------
%  Run GLM for each analysis type
%% -------------------------------------------------------------------------

for aIdx = 1:numel(analysisTypes)
    aType  = analysisTypes{aIdx};
    outDir = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', subLabel, aType);
    if ~exist(outDir, 'dir'); mkdir(outDir); end

    fprintf('\n=== %s GLM for %s ===\n', upper(aType), subLabel);

    glmSpec.dir              = {outDir};
    glmSpec.timing.units     = 'secs';
    glmSpec.timing.RT        = TR;
    glmSpec.bases.hrf.derivs = [1 1];
    glmSpec.volt             = 1;
    glmSpec.global           = 'None';
    glmSpec.mthresh          = mthreshUsed;
    if isempty(explicitMaskFile)
        glmSpec.mask         = {''};
    else
        glmSpec.mask         = {explicitMaskFile};
    end
    glmSpec.cvi              = 'AR(1)';
    glmSpec.sess             = struct();

    for r = 1:nRuns
        glmSpec.sess(r).scans = allScans{r};
        glmSpec.sess(r).hpf   = 128;

        if strcmp(aType, 'cue')
            glmSpec.sess(r).cond = build_cue_conditions(allEvents{r});
        elseif strcmp(aType, 'success')
            glmSpec.sess(r).cond = build_success_conditions( ...
                allEvents{r}, allItemCodes{r}, allRunTypes{r});
        elseif strcmp(aType, 'accuracy')
            glmSpec.sess(r).cond = build_accuracy_conditions(allEvents{r}, allRunTypes{r});
        else
            glmSpec.sess(r).cond = build_feedback_conditions(allEvents{r});
        end

        if ~isempty(allMotion{r})
            for mp = 1:6
                glmSpec.sess(r).regress(mp).name = sprintf('motion_%d', mp);
                glmSpec.sess(r).regress(mp).val  = allMotion{r}(:, mp);
            end
        end
    end

    fprintf('Specifying GLM...\n');
    spmMatFile = fullfile(outDir, 'SPM.mat');
    if exist(spmMatFile, 'file'); delete(spmMatFile); end   % avoid overwrite prompt
    specJob{1}.spm.stats.fmri_spec = glmSpec;
    spm_jobman('run', specJob);

    fprintf('Estimating GLM...\n');
    estJob{1}.spm.stats.fmri_est.spmmat           = {spmMatFile};
    estJob{1}.spm.stats.fmri_est.write_residuals  = 0;
    estJob{1}.spm.stats.fmri_est.method.Classical = 1;
    spm_jobman('run', estJob);

    fprintf('Setting up contrasts...\n');
    load(spmMatFile, 'SPM');
    if strcmp(aType, 'cue')
        contrasts = define_cue_conditions(SPM);
    elseif strcmp(aType, 'success')
        contrasts = define_success_contrasts(SPM);
    elseif strcmp(aType, 'accuracy')
        contrasts = define_accuracy_contrasts(SPM);
    elseif strcmp(aType, 'training')
        contrasts = define_training_contrasts(SPM);
    else
        contrasts = define_feedback_contrasts(SPM);
    end
    conJob{1}.spm.stats.con.spmmat  = {spmMatFile};
    conJob{1}.spm.stats.con.consess = contrasts;
    conJob{1}.spm.stats.con.delete  = 1;
    spm_jobman('run', conJob);

    fprintf('GLM complete for %s (%s). Results: %s\n', subLabel, aType, outDir);
end

end  % function glm_firstlevel_univariate


%% =========================================================================
%  Condition builders
%% =========================================================================

function cond = build_cue_conditions(events)
% Build SPM condition structure for cue-onset analysis (prereg1 H1).
%
% Timing: cue_onset_time (row 6) — moment the cue card appeared on screen.
%   Training: cue_onset_time == flip_time (card is the cue), duration = 3 s.
%   All other trial types: duration = 0 (stick function).
%
% Accuracy filter: only correctly answered trials (accuracy == 1).
%   Training trials have accuracy == NaN and are always included.

% Trials to keep: correct responses OR training (NaN accuracy)
correct = isnan(events.accuracy) | events.accuracy == 1;

% Additional rule: exclude an UPDATE trial if the immediately following
% POST_SWAP trial was incorrect. Both trials are dropped in that case.
nT = numel(events.trial_type);
valid_update = true(nT, 1);
for t = 1:nT-1
    if strcmp(events.trial_type{t}, 'UPDATE') && ...
       strcmp(events.trial_type{t+1}, 'POST_SWAP') && ...
       events.accuracy(t+1) ~= 1
        valid_update(t) = false;
    end
end

cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});

trialTypes = {'TRAIN', 'UPDATE', 'NOUPDATE', 'POST_SWAP'};
for i = 1:numel(trialTypes)
    if strcmp(trialTypes{i}, 'UPDATE')
        idx = strcmp(events.trial_type, 'UPDATE') & correct & valid_update;
    else
        idx = strcmp(events.trial_type, trialTypes{i}) & correct;
    end
    if ~any(idx); continue; end
    n = sum(idx);

    if strcmp(trialTypes{i}, 'TRAIN')
        dur = repmat(3.0, n, 1);
    else
        dur = zeros(n, 1);
    end

    cond(end+1).name     = trialTypes{i};
    cond(end).onset      = events.cue_onset_time(idx);
    cond(end).duration   = dur;
    cond(end).tmod       = 0;
    cond(end).pmod       = struct('name', {}, 'param', {}, 'poly', {});
    cond(end).orth       = 1;
    fprintf('  Condition %s: %d trials (correct only).\n', trialTypes{i}, n);
end

% INCORRECT: all swap-run trials with accuracy == 0, collapsed into one
% regressor so incorrect responses are modelled rather than absorbed into
% the implicit baseline.  Training trials (NaN accuracy) are never included.
incorrectIdx = events.accuracy == 0;
if any(incorrectIdx)
    n = sum(incorrectIdx);
    cond(end+1).name     = 'INCORRECT';
    cond(end).onset      = events.cue_onset_time(incorrectIdx);
    cond(end).duration   = zeros(n, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = struct('name', {}, 'param', {}, 'poly', {});
    cond(end).orth       = 1;
    fprintf('  Condition INCORRECT: %d trials.\n', n);
end
end

function cond = build_feedback_conditions(events)
% Build SPM condition structure for feedback-onset analysis (prereg2 H1).
%
% Timing: flip_time (row 2) — moment the selected card was flipped and
%   the image revealed. This is the RS-critical event (prereg2 H1).
%   Training: flip_time == cue_onset_time, duration = 3 s.
%   All other trial types: duration = 0 (stick function).
%
% Accuracy filter: only correctly answered trials (accuracy == 1).
%   Training trials have accuracy == NaN and are always included.
%
% RS logic (prereg2 H1):
%   UPDATE    = first encounter of item at new location (after swap).
%   POST_SWAP = immediate next encounter at that same new location (steps==1).
%   RS predicts suppression at POST_SWAP relative to UPDATE, because the
%   new item-location pairing was already encoded on the UPDATE trial.
%   Contrast: FEEDBACK_UPDATE > FEEDBACK_POST_SWAP.
%
%   NOUPDATE and TRAIN are included as nuisance regressors.

% Trials to keep: correct responses OR training (NaN accuracy)
correct = isnan(events.accuracy) | events.accuracy == 1;

% Additional rule: exclude an UPDATE trial if the immediately following
% POST_SWAP trial was incorrect. Both trials are dropped in that case.
nT = numel(events.trial_type);
valid_update = true(nT, 1);
for t = 1:nT-1
    if strcmp(events.trial_type{t}, 'UPDATE') && ...
       strcmp(events.trial_type{t+1}, 'POST_SWAP') && ...
       events.accuracy(t+1) ~= 1
        valid_update(t) = false;
    end
end

cond = struct('name', {}, 'onset', {}, 'duration', {}, 'tmod', {}, 'pmod', {}, 'orth', {});

trialTypes = {'UPDATE',          'POST_SWAP',          'NOUPDATE',          'TRAIN'};
condNames  = {'FEEDBACK_UPDATE', 'FEEDBACK_POST_SWAP', 'FEEDBACK_NOUPDATE', 'FEEDBACK_TRAIN'};

for i = 1:numel(trialTypes)
    if strcmp(trialTypes{i}, 'UPDATE')
        idx = strcmp(events.trial_type, 'UPDATE') & correct & valid_update;
    else
        idx = strcmp(events.trial_type, trialTypes{i}) & correct;
    end
    if ~any(idx); continue; end
    n = sum(idx);

    if strcmp(trialTypes{i}, 'TRAIN')
        dur = repmat(3.0, n, 1);
    else
        dur = zeros(n, 1);
    end

    cond(end+1).name     = condNames{i};
    cond(end).onset      = events.flip_time(idx);
    cond(end).duration   = dur;
    cond(end).tmod       = 0;
    cond(end).pmod       = struct('name', {}, 'param', {}, 'poly', {});
    cond(end).orth       = 1;
    fprintf('  Condition %s: %d events (correct only).\n', condNames{i}, n);
end
end


%% =========================================================================
%  Contrast builders
%% =========================================================================

function contrasts = define_cue_conditions(SPM)
% T-contrasts for cue-onset GLM.
%
% Key design point: TRAIN is only in training runs (1, 4); UPDATE/NOUPDATE/
% POST_SWAP are only in swap runs (2, 3, 5, 6).  Cross-session contrasts
% (e.g. TRAIN > NOUPDATE) therefore require collecting condition columns
% globally across all sessions before building the contrast vector.
% A per-run loop that demands both conditions in the same session would
% produce an all-zero vector, which causes spm_FcUtil to error.
%
% Weights are normalised so each condition's total weight sums to ±1,
% giving equal influence regardless of how many sessions contain it.

nBfPerCond = 3;
nCols      = size(SPM.xX.X, 2);

% --- 1. Collect canonical-HRF columns for each condition across all sessions
trainCols     = [];
updateCols    = [];
noupCols      = [];
pswapCols     = [];
incorrectCols = [];

for r = 1:numel(SPM.Sess)
    colOffset = SPM.Sess(r).col(1) - 1;
    for k = 1:numel(SPM.Sess(r).U)
        name         = SPM.Sess(r).U(k).name{1};
        canonicalCol = colOffset + (k-1)*nBfPerCond + 1;
        switch name
            case 'TRAIN';     trainCols(end+1)     = canonicalCol; %#ok<AGROW>
            case 'UPDATE';    updateCols(end+1)    = canonicalCol; %#ok<AGROW>
            case 'NOUPDATE';  noupCols(end+1)      = canonicalCol; %#ok<AGROW>
            case 'POST_SWAP'; pswapCols(end+1)     = canonicalCol; %#ok<AGROW>
            case 'INCORRECT'; incorrectCols(end+1) = canonicalCol; %#ok<AGROW>
        end
    end
end

% --- 2. Build contrast vectors with normalised weights
% con1: UPDATE > NOUPDATE  (within swap sessions, balanced)
con1 = zeros(1, nCols);
if ~isempty(updateCols) && ~isempty(noupCols)
    con1(updateCols) =  1 / numel(updateCols);
    con1(noupCols)   = -1 / numel(noupCols);
end

% con2: TRAIN > NOUPDATE  (cross-session: training runs vs swap runs)
con2 = zeros(1, nCols);
if ~isempty(trainCols) && ~isempty(noupCols)
    con2(trainCols) =  1 / numel(trainCols);
    con2(noupCols)  = -1 / numel(noupCols);
end

% con3: TRAIN > all non-training cue onsets  (cross-session)
con3         = zeros(1, nCols);
nonTrainCols = [updateCols, noupCols, pswapCols];
if ~isempty(trainCols) && ~isempty(nonTrainCols)
    con3(trainCols)     =  1 / numel(trainCols);
    con3(nonTrainCols)  = -1 / numel(nonTrainCols);
end

% --- 3. Assemble contrast cell
contrasts{1}.tcon.name    = 'UPDATE_gt_NoUPDATE';
contrasts{1}.tcon.convec  = con1;
contrasts{1}.tcon.sessrep = 'none';

contrasts{2}.tcon.name    = 'NoUPDATE_gt_UPDATE';
contrasts{2}.tcon.convec  = -con1;
contrasts{2}.tcon.sessrep = 'none';

contrasts{3}.tcon.name    = 'TRAIN_gt_NoUPDATE';
contrasts{3}.tcon.convec  = con2;
contrasts{3}.tcon.sessrep = 'none';

contrasts{4}.tcon.name    = 'NoUPDATE_gt_TRAIN';
contrasts{4}.tcon.convec  = -con2;
contrasts{4}.tcon.sessrep = 'none';

contrasts{5}.tcon.name    = 'TRAIN_gt_AllCueOnsets';
contrasts{5}.tcon.convec  = con3;
contrasts{5}.tcon.sessrep = 'none';

contrasts{6}.tcon.name    = 'AllCueOnsets_gt_TRAIN';
contrasts{6}.tcon.convec  = -con3;
contrasts{6}.tcon.sessrep = 'none';

% con_ci: all correct testing trials > incorrect testing trials
% Correct = UPDATE + NOUPDATE + POST_SWAP (swap-run conditions with accuracy==1)
% Incorrect = INCORRECT regressor (accuracy==0, any trial type)
con_ci = zeros(1, nCols);
correctTestCols = [updateCols, noupCols, pswapCols];
if ~isempty(correctTestCols) && ~isempty(incorrectCols)
    con_ci(correctTestCols) =  1 / numel(correctTestCols);
    con_ci(incorrectCols)   = -1 / numel(incorrectCols);
end

contrasts{7}.tcon.name    = 'Correct_gt_Incorrect';
contrasts{7}.tcon.convec  = con_ci;
contrasts{7}.tcon.sessrep = 'none';

contrasts{8}.tcon.name    = 'Incorrect_gt_Correct';
contrasts{8}.tcon.convec  = -con_ci;
contrasts{8}.tcon.sessrep = 'none';
end

function contrasts = define_feedback_contrasts(SPM)
% T-contrasts for feedback-onset GLM (prereg2 H1).
%
% Same cross-session issue as the cue GLM: FEEDBACK_TRAIN is only in
% training runs; FEEDBACK_UPDATE/POST_SWAP/NOUPDATE are only in swap runs.
% Contrasts involving TRAIN require global column collection.
%
% Weights are normalised so each condition's total weight sums to ±1.

nBfPerCond = 3;
nCols      = size(SPM.xX.X, 2);

% --- 1. Collect canonical-HRF columns for each condition across all sessions
trainCols  = [];
updateCols = [];
pswapCols  = [];
noupCols   = [];

for r = 1:numel(SPM.Sess)
    colOffset = SPM.Sess(r).col(1) - 1;
    for k = 1:numel(SPM.Sess(r).U)
        name         = SPM.Sess(r).U(k).name{1};
        canonicalCol = colOffset + (k-1)*nBfPerCond + 1;
        switch name
            case 'FEEDBACK_TRAIN';     trainCols(end+1)  = canonicalCol; %#ok<AGROW>
            case 'FEEDBACK_UPDATE';    updateCols(end+1) = canonicalCol; %#ok<AGROW>
            case 'FEEDBACK_POST_SWAP'; pswapCols(end+1)  = canonicalCol; %#ok<AGROW>
            case 'FEEDBACK_NOUPDATE';  noupCols(end+1)   = canonicalCol; %#ok<AGROW>
        end
    end
end

% --- 2. Build contrast vectors with normalised weights

% con_rs: FEEDBACK_UPDATE > FEEDBACK_POST_SWAP  (RS contrast, within swap sessions)
con_rs = zeros(1, nCols);
if ~isempty(updateCols) && ~isempty(pswapCols)
    con_rs(updateCols) =  1 / numel(updateCols);
    con_rs(pswapCols)  = -1 / numel(pswapCols);
end

% con_un: FEEDBACK_UPDATE > (FEEDBACK_POST_SWAP + FEEDBACK_NOUPDATE)
% Both post-swap and no-update trials form the no-swap baseline.
con_un = zeros(1, nCols);
allNoupCols = [pswapCols, noupCols];
if ~isempty(updateCols) && ~isempty(allNoupCols)
    con_un(updateCols)   =  1 / numel(updateCols);
    con_un(allNoupCols)  = -1 / numel(allNoupCols);
end

% con_tn: FEEDBACK_TRAIN > FEEDBACK_NOUPDATE  (cross-session)
con_tn = zeros(1, nCols);
if ~isempty(trainCols) && ~isempty(noupCols)
    con_tn(trainCols) =  1 / numel(trainCols);
    con_tn(noupCols)  = -1 / numel(noupCols);
end

% con_tu: FEEDBACK_TRAIN > FEEDBACK_UPDATE  (cross-session)
con_tu = zeros(1, nCols);
if ~isempty(trainCols) && ~isempty(updateCols)
    con_tu(trainCols)  =  1 / numel(trainCols);
    con_tu(updateCols) = -1 / numel(updateCols);
end

% con_pn: FEEDBACK_POST_SWAP > FEEDBACK_NOUPDATE  (within swap sessions)
con_pn = zeros(1, nCols);
if ~isempty(pswapCols) && ~isempty(noupCols)
    con_pn(pswapCols) =  1 / numel(pswapCols);
    con_pn(noupCols)  = -1 / numel(noupCols);
end

% con_tall: FEEDBACK_TRAIN > (FEEDBACK_UPDATE + FEEDBACK_NOUPDATE) / 2  (cross-session)
% If UPDATE was fully excluded, fall back to TRAIN > NOUPDATE only.
con_tall  = zeros(1, nCols);
swapCols  = [updateCols, noupCols];   % all non-training swap feedback conditions
if ~isempty(trainCols) && ~isempty(swapCols)
    con_tall(trainCols) =  1 / numel(trainCols);
    con_tall(swapCols)  = -1 / numel(swapCols);
end

% --- 3. Assemble contrast cell
contrasts{1}.tcon.name    = 'RS_Update_gt_PostSwap';
contrasts{1}.tcon.convec  = con_rs;
contrasts{1}.tcon.sessrep = 'none';

contrasts{2}.tcon.name    = 'RS_PostSwap_gt_Update';
contrasts{2}.tcon.convec  = -con_rs;
contrasts{2}.tcon.sessrep = 'none';

contrasts{3}.tcon.name    = 'Update_gt_NoUpdate';
contrasts{3}.tcon.convec  = con_un;
contrasts{3}.tcon.sessrep = 'none';

contrasts{4}.tcon.name    = 'NoUpdate_gt_Update';
contrasts{4}.tcon.convec  = -con_un;
contrasts{4}.tcon.sessrep = 'none';

contrasts{5}.tcon.name    = 'Train_gt_NoUpdate_feedback';
contrasts{5}.tcon.convec  = con_tn;
contrasts{5}.tcon.sessrep = 'none';

contrasts{6}.tcon.name    = 'NoUpdate_gt_Train_feedback';
contrasts{6}.tcon.convec  = -con_tn;
contrasts{6}.tcon.sessrep = 'none';

contrasts{7}.tcon.name    = 'Train_gt_SwapAndNoUpdate_feedback';
contrasts{7}.tcon.convec  = con_tall;
contrasts{7}.tcon.sessrep = 'none';

contrasts{8}.tcon.name    = 'SwapAndNoUpdate_gt_Train_feedback';
contrasts{8}.tcon.convec  = -con_tall;
contrasts{8}.tcon.sessrep = 'none';

contrasts{9}.tcon.name    = 'Train_gt_Update_feedback';
contrasts{9}.tcon.convec  = con_tu;
contrasts{9}.tcon.sessrep = 'none';

contrasts{10}.tcon.name    = 'Update_gt_Train_feedback';
contrasts{10}.tcon.convec  = -con_tu;
contrasts{10}.tcon.sessrep = 'none';

contrasts{11}.tcon.name    = 'PostSwap_gt_NoUpdate_feedback';
contrasts{11}.tcon.convec  = con_pn;
contrasts{11}.tcon.sessrep = 'none';

contrasts{12}.tcon.name    = 'NoUpdate_gt_PostSwap_feedback';
contrasts{12}.tcon.convec  = -con_pn;
contrasts{12}.tcon.sessrep = 'none';
end


%% =========================================================================
%  Contrast builder — training comparisons only (analysisType = 'training')
%% =========================================================================

function contrasts = define_training_contrasts(SPM)
% T-contrasts for the training GLM (feedback-onset design, output .../training/).
%
% Identical design matrix to the feedback GLM — the same four conditions
% (FEEDBACK_TRAIN / UPDATE / POST_SWAP / NOUPDATE) are modelled — but only
% the four training comparisons are estimated:
%
%   1. Train_gt_NoUpdate_feedback
%   2. NoUpdate_gt_Train_feedback
%   3. Train_gt_Update_feedback
%   4. Update_gt_Train_feedback
%
% IMPORTANT — these are cross-session contrasts. FEEDBACK_TRAIN occurs only
% in training runs (1, 4); UPDATE/NOUPDATE occur only in swap runs
% (2, 3, 5, 6). The comparison is therefore confounded with run and with
% anything that differs between sessions (drift, head position, arousal,
% time on task). Condition columns must be collected globally across
% sessions — a per-run loop requiring both conditions in the same session
% yields an all-zero vector and makes spm_FcUtil error.
%
% Weights are normalised so each condition's total weight sums to ±1,
% giving equal influence regardless of how many sessions contain it.

nBfPerCond = 3;
nCols      = size(SPM.xX.X, 2);

% --- 1. Collect canonical-HRF columns for each condition across all sessions
trainCols  = [];
updateCols = [];
noupCols   = [];

for r = 1:numel(SPM.Sess)
    colOffset = SPM.Sess(r).col(1) - 1;
    for k = 1:numel(SPM.Sess(r).U)
        name         = SPM.Sess(r).U(k).name{1};
        canonicalCol = colOffset + (k-1)*nBfPerCond + 1;
        switch name
            case 'FEEDBACK_TRAIN';    trainCols(end+1)  = canonicalCol; %#ok<AGROW>
            case 'FEEDBACK_UPDATE';   updateCols(end+1) = canonicalCol; %#ok<AGROW>
            case 'FEEDBACK_NOUPDATE'; noupCols(end+1)   = canonicalCol; %#ok<AGROW>
        end
    end
end

if isempty(trainCols)
    error(['No FEEDBACK_TRAIN columns found in the design matrix. ' ...
           'Training runs (1, 4) appear to be missing or contain no correct trials.']);
end
if isempty(noupCols) && isempty(updateCols)
    error('No FEEDBACK_UPDATE or FEEDBACK_NOUPDATE columns found in the design matrix.');
end

% --- 2. Build contrast vectors with normalised weights
% con_tn: FEEDBACK_TRAIN > FEEDBACK_NOUPDATE
con_tn = zeros(1, nCols);
if ~isempty(noupCols)
    con_tn(trainCols) =  1 / numel(trainCols);
    con_tn(noupCols)  = -1 / numel(noupCols);
end

% con_tu: FEEDBACK_TRAIN > FEEDBACK_UPDATE
con_tu = zeros(1, nCols);
if ~isempty(updateCols)
    con_tu(trainCols)  =  1 / numel(trainCols);
    con_tu(updateCols) = -1 / numel(updateCols);
end

% --- 3. Assemble contrast cell, skipping any that could not be built
contrasts = {};

if any(con_tn)
    contrasts{end+1} = tcon_su('Train_gt_NoUpdate_feedback',  con_tn);
    contrasts{end+1} = tcon_su('NoUpdate_gt_Train_feedback', -con_tn);
else
    warning('FEEDBACK_NOUPDATE missing — skipping Train vs NoUpdate contrasts.');
end

if any(con_tu)
    contrasts{end+1} = tcon_su('Train_gt_Update_feedback',  con_tu);
    contrasts{end+1} = tcon_su('Update_gt_Train_feedback', -con_tu);
else
    warning('FEEDBACK_UPDATE missing — skipping Train vs Update contrasts.');
end

fprintf('  Training GLM: %d contrasts defined.\n', numel(contrasts));
end


%% =========================================================================
%  Condition + contrast builders — accuracy (correct vs incorrect feedback)
%% =========================================================================
%
% Separate GLM (own output folder .../accuracy/), so the cue, feedback and
% success contrasts are unaffected. Models every testing trial at FEEDBACK
% onset (flip_time), collapsed by response accuracy regardless of trial type:
%   CORRECT        — accuracy == 1 (UPDATE/POST_SWAP/NOUPDATE)
%   INCORRECT      — accuracy == 0 (any trial type)
%   FEEDBACK_TRAIN — training trials (NaN accuracy), nuisance (training runs)
% Contrasts: Correct_gt_Incorrect_feedback, Incorrect_gt_Correct_feedback.

function cond = build_accuracy_conditions(events, runType)
cond      = struct('name', {}, 'onset', {}, 'duration', {}, ...
                   'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = repmat(3.0, nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

correctMask   = events.accuracy == 1;
incorrectMask = events.accuracy == 0;

if any(correctMask)
    n = sum(correctMask);
    cond(end+1).name     = 'CORRECT';
    cond(end).onset      = events.flip_time(correctMask);
    cond(end).duration   = zeros(n, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  CORRECT: %d events\n', n);
end

if any(incorrectMask)
    n = sum(incorrectMask);
    cond(end+1).name     = 'INCORRECT';
    cond(end).onset      = events.flip_time(incorrectMask);
    cond(end).duration   = zeros(n, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  INCORRECT: %d events\n', n);
end
end  % build_accuracy_conditions


function contrasts = define_accuracy_contrasts(SPM)
% CORRECT and INCORRECT appear only in swap runs. Weights normalised per
% condition (sum to ±1) across sessions.
nBfPerCond = 3;
nCols      = size(SPM.xX.X, 2);

correctCols   = [];
incorrectCols = [];
for r = 1:numel(SPM.Sess)
    colOffset = SPM.Sess(r).col(1) - 1;
    for k = 1:numel(SPM.Sess(r).U)
        name         = SPM.Sess(r).U(k).name{1};
        canonicalCol = colOffset + (k-1)*nBfPerCond + 1;
        switch name
            case 'CORRECT';   correctCols(end+1)   = canonicalCol; %#ok<AGROW>
            case 'INCORRECT'; incorrectCols(end+1) = canonicalCol; %#ok<AGROW>
        end
    end
end

con_ci = zeros(1, nCols);
if ~isempty(correctCols) && ~isempty(incorrectCols)
    con_ci(correctCols)   =  1 / numel(correctCols);
    con_ci(incorrectCols) = -1 / numel(incorrectCols);
end

contrasts{1}.tcon.name    = 'Correct_gt_Incorrect_feedback';
contrasts{1}.tcon.convec  = con_ci;
contrasts{1}.tcon.sessrep = 'none';

contrasts{2}.tcon.name    = 'Incorrect_gt_Correct_feedback';
contrasts{2}.tcon.convec  = -con_ci;
contrasts{2}.tcon.sessrep = 'none';

fprintf('  [accuracy contrasts] correct_cols=%d  incorrect_cols=%d\n', ...
    numel(correctCols), numel(incorrectCols));
end  % define_accuracy_contrasts


%% =========================================================================
%  Condition builder — success
%% =========================================================================

function cond = build_success_conditions(events, itemCodes, runType)
% Build SPM condition struct for the update-success GLM (feedback onsets).
%
% Training runs: single FEEDBACK_TRAIN nuisance regressor (no classification).
%
% Swap runs: UPDATE trials are classified via classify_update_trials() into
%   UPDATE_success or UPDATE_fail (see that function for the 3-criterion
%   definition). POST_SWAP, NOUPDATE, and INCORRECT are also modelled so
%   that no events are absorbed into the implicit baseline.

cond      = struct('name', {}, 'onset', {}, 'duration', {}, ...
                   'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = repmat(3.0, nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

% Swap run — classify UPDATE trials
[successMask, failMask] = classify_update_trials(events, itemCodes);
correct = events.accuracy == 1;

% ---- UPDATE_success --------------------------------------------------------
if any(successMask)
    nS = sum(successMask);
    cond(end+1).name     = 'UPDATE_success';
    cond(end).onset      = events.flip_time(successMask);
    cond(end).duration   = zeros(nS, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  UPDATE_success: %d trials\n', nS);
end

% ---- UPDATE_fail -----------------------------------------------------------
if any(failMask)
    nF = sum(failMask);
    cond(end+1).name     = 'UPDATE_fail';
    cond(end).onset      = events.flip_time(failMask);
    cond(end).duration   = zeros(nF, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  UPDATE_fail: %d trials\n', nF);
end

% ---- POST_SWAP (nuisance) --------------------------------------------------
pswapMask = strcmp(events.trial_type, 'POST_SWAP') & correct;
if any(pswapMask)
    nP = sum(pswapMask);
    cond(end+1).name     = 'POST_SWAP';
    cond(end).onset      = events.flip_time(pswapMask);
    cond(end).duration   = zeros(nP, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  POST_SWAP (nuisance): %d events\n', nP);
end

% ---- NOUPDATE (comparison) -------------------------------------------------
noupMask = strcmp(events.trial_type, 'NOUPDATE') & correct;
if any(noupMask)
    nN = sum(noupMask);
    cond(end+1).name     = 'NOUPDATE';
    cond(end).onset      = events.flip_time(noupMask);
    cond(end).duration   = zeros(nN, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  NOUPDATE (comparison): %d events\n', nN);
end

% ---- INCORRECT (nuisance) --------------------------------------------------
incorrectMask = events.accuracy == 0;
if any(incorrectMask)
    nI = sum(incorrectMask);
    cond(end+1).name     = 'INCORRECT';
    cond(end).onset      = events.flip_time(incorrectMask);
    cond(end).duration   = zeros(nI, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  INCORRECT (nuisance): %d events\n', nI);
end
end  % build_success_conditions


%% =========================================================================
%  Update classifier — success vs fail
%% =========================================================================

function [successMask, failMask] = classify_update_trials(events, itemCodes)
% Classify each UPDATE trial as a successful or failed memory update.
%
% Three-criterion definition:
%   (1) Trial t is a correctly answered UPDATE trial (accuracy == 1).
%   (2) Trial t+1 is a POST_SWAP trial and is correctly answered.
%   (3) The next UPDATE or NOUPDATE trial after t+1 in the same run whose
%       item_code matches item_code(t) is also correctly answered.
%
% Trials where (3) cannot be resolved — either because no matching future
% trial exists in the run, or because item_code(t) is NaN — are excluded
% from BOTH masks (treated as undeterminable).
%
% Inputs:
%   events    — event struct from load_trials (swap run)
%   itemCodes — numeric column vector of item_code values (row 3 of TSV);
%               NaN entries are treated as missing.

nT          = events.n_trials;
correct     = events.accuracy == 1;
successMask = false(nT, 1);
failMask    = false(nT, 1);

for t = 1:nT

    % Gate: must be a correct UPDATE trial
    if ~strcmp(events.trial_type{t}, 'UPDATE'); continue; end
    if ~correct(t);                             continue; end

    % Criterion 2: immediate next trial must be POST_SWAP and correct
    if t >= nT; continue; end   % no t+1 in this run
    postswapOk = strcmp(events.trial_type{t+1}, 'POST_SWAP') && correct(t+1);

    % Criterion 3: next UPDATE or NOUPDATE with the same item_code after t+1
    thisCode  = itemCodes(t);
    if isnan(thisCode)
        continue;   % can't match → undeterminable, exclude
    end

    futureIdx = NaN;
    for j = t + 2 : nT
        tt = events.trial_type{j};
        if (strcmp(tt, 'UPDATE') || strcmp(tt, 'NOUPDATE')) && ...
           ~isnan(itemCodes(j)) && itemCodes(j) == thisCode
            futureIdx = j;
            break;
        end
    end

    if isnan(futureIdx)
        continue;   % no re-encounter found in this run → undeterminable
    end

    futureOk = correct(futureIdx);

    if postswapOk && futureOk
        successMask(t) = true;
    else
        failMask(t) = true;
    end
end

fprintf('  [classify_update_trials] success=%d  fail=%d  excluded=%d\n', ...
    sum(successMask), sum(failMask), ...
    sum(strcmp(events.trial_type, 'UPDATE') & correct) - sum(successMask) - sum(failMask));
end  % classify_update_trials


%% =========================================================================
%  Contrast builder — success
%% =========================================================================

function contrasts = define_success_contrasts(SPM)
% T-contrasts for the update-success GLM.
%
% Conditions present in swap runs: UPDATE_success, UPDATE_fail, POST_SWAP,
% NOUPDATE, INCORRECT.  Training runs have FEEDBACK_TRAIN only.
%
% Cross-session note: UPDATE_success and UPDATE_fail only appear in swap runs;
% NOUPDATE also only in swap runs.  Weights are normalised per condition.

nBfPerCond = 3;
nCols      = size(SPM.xX.X, 2);

successCols = [];
failCols    = [];
noupCols    = [];

for r = 1:numel(SPM.Sess)
    colOffset = SPM.Sess(r).col(1) - 1;
    for k = 1:numel(SPM.Sess(r).U)
        name         = SPM.Sess(r).U(k).name{1};
        canonicalCol = colOffset + (k-1)*nBfPerCond + 1;
        switch name
            case 'UPDATE_success'; successCols(end+1) = canonicalCol; %#ok<AGROW>
            case 'UPDATE_fail';    failCols(end+1)    = canonicalCol; %#ok<AGROW>
            case 'NOUPDATE';       noupCols(end+1)    = canonicalCol; %#ok<AGROW>
        end
    end
end

mkCon = @(pos, neg) make_success_con(nCols, pos, neg);

% 1/2. Success vs Fail (and reverse)
con_sf = mkCon(successCols, failCols);

% 3/4. Success vs NOUPDATE (and reverse)
con_sn = mkCon(successCols, noupCols);

% 5/6. Fail vs NOUPDATE (and reverse)
con_fn = mkCon(failCols, noupCols);

contrasts = {};
contrasts{end+1} = tcon_su('UPDATE_success_gt_UPDATE_fail',   con_sf);
contrasts{end+1} = tcon_su('UPDATE_fail_gt_UPDATE_success',  -con_sf);
contrasts{end+1} = tcon_su('UPDATE_success_gt_NOUPDATE',      con_sn);
contrasts{end+1} = tcon_su('NOUPDATE_gt_UPDATE_success',     -con_sn);
contrasts{end+1} = tcon_su('UPDATE_fail_gt_NOUPDATE',         con_fn);
contrasts{end+1} = tcon_su('NOUPDATE_gt_UPDATE_fail',        -con_fn);

fprintf('  [success contrasts] success_cols=%d  fail_cols=%d  noupdate_cols=%d\n', ...
    numel(successCols), numel(failCols), numel(noupCols));
end  % define_success_contrasts

function cv = make_success_con(nCols, posIdx, negIdx)
cv = zeros(1, nCols);
if ~isempty(posIdx); cv(posIdx) =  1 / numel(posIdx); end
if ~isempty(negIdx); cv(negIdx) = -1 / numel(negIdx); end
end

function entry = tcon_su(name, convec)
entry.tcon.name    = name;
entry.tcon.convec  = convec;
entry.tcon.sessrep = 'none';
end



%% =========================================================================
%  Utility: validate event onsets against run duration
%% =========================================================================

function validate_onsets(events, runDuration, subLabel, runNum)
% VALIDATE_ONSETS  Error if any raw event onset falls outside the scan window.
%
% Operates on the unfiltered events struct from load_trials so that
% out-of-bounds events are caught regardless of accuracy or trial type.
% Checks both cue_onset_time and flip_time.
%
% Valid range: 0 <= onset < runDuration  (runDuration = nVols * TR)

onsetFields = {'cue_onset_time', 'flip_time'};
nBad = 0;

for f = 1:numel(onsetFields)
    field = onsetFields{f};
    if ~isfield(events, field); continue; end
    onsets   = events.(field);
    onsets   = onsets(~isnan(onsets));  % NaN = absent in training, skip
    tooEarly = onsets < 0;
    tooLate  = onsets >= runDuration;

    if any(tooEarly)
        warning('[%s run-%02d] Field "%s": %d onset(s) < 0 (min = %.3f s).', ...
            subLabel, runNum, field, sum(tooEarly), min(onsets));
        nBad = nBad + sum(tooEarly);
    end
    if any(tooLate)
        warning('[%s run-%02d] Field "%s": %d onset(s) >= run duration (%.1f s, max = %.3f s).', ...
            subLabel, runNum, field, sum(tooLate), runDuration, max(onsets));
        nBad = nBad + sum(tooLate);
    end
end

if nBad > 0
    warning(['[%s run-%02d] %d event onset(s) fall outside the scan window (0 – %.1f s). ' ...
             'Out-of-window events will be excluded from the GLM.'], ...
             subLabel, runNum, nBad, runDuration);
end
end


%% =========================================================================
%  Helper: trim events to scan window
%% =========================================================================

function events = trim_events_to_window(events, runDuration)
% Remove trials where any timing field falls outside [0, runDuration).
% Operates on all numeric and cell array fields of length n_trials.

onsetFields = {'cue_onset_time', 'flip_time'};
keep = true(events.n_trials, 1);
for f = 1:numel(onsetFields)
    fn = onsetFields{f};
    if ~isfield(events, fn); continue; end
    t    = events.(fn);
    keep = keep & (isnan(t) | (t >= 0 & t < runDuration));
end

nDropped = sum(~keep);
if nDropped > 0
    fprintf('    [trim] Dropped %d trial(s) with onsets outside [0, %.1f s).\n', ...
            nDropped, runDuration);
end

% Apply mask to every field that is an array of length n_trials
fnames = fieldnames(events);
for f = 1:numel(fnames)
    fn  = fnames{f};
    val = events.(fn);
    if (isnumeric(val) || iscell(val)) && numel(val) == events.n_trials
        events.(fn) = val(keep);
    end
end
events.n_trials = sum(keep);
end



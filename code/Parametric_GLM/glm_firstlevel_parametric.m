function glm_firstlevel_parametric(subNum, bidsPath, analysisType, contrasts_only)
% GLM_FIRSTLEVEL_PARAMETRIC  First-level GLMs with parametric modulators.
%
% Three analysis types, all using canonical HRF + temporal + dispersion
% derivatives ([1 1], Bf = 3).  Each condition with P pmods contributes
% Bf*(1+P) columns in the design matrix.
%
% Behavioural values come from the cleaned trial table (load_trials.m).
% "Row N" in the comments below is the row of the old transposed event TSV
% (Onset_files_coding.txt); the table column that replaces it is:
%   row  8 — RT               -> response_time (cue removal → first button press)
%   row  9 — selection_time   -> selection_time (first button press → card selection)
%   row 12 — distance         -> not in the table ('pm_dis' is not in Methods)
%   rows 13–16 — similarity   -> similarity_V1, _V2, _V4, _IT
%
% -------------------------------------------------------------------------
% 'pm_rt' — Cue-onset GLM modulated by reaction time.
% -------------------------------------------------------------------------
%
%   Onset field: cue_onset_time.
%
%   RECALL (swap runs, correct trials — UPDATE + NOUPDATE + POST_SWAP
%           collapsed):
%     Parametric modulator: RT (row 8).  Trials with NaN RT excluded.
%
%   ENCODING (training runs, all trials):
%     Parametric modulator: constant = 3 (encoding exposure duration).
%     NOTE: SPM mean-centres pmods, so a constant pmod becomes a zero
%     column after centring.  The ENCODING pmod is therefore degenerate
%     and RECALL_pmod_gt_ENCODING_pmod reduces to RECALL_pmod_gt_zero.
%
%   Contrasts (5):
%     RECALL_pmod_gt_zero           — RT modulation during recall vs baseline
%     zero_gt_RECALL_pmod           — negative RT modulation
%     RECALL_base_gt_ENCODING_base  — mean recall > mean encoding activation
%     ENCODING_base_gt_RECALL_base  — reverse
%     RECALL_pmod_gt_ENCODING_pmod  — equivalent to RECALL_pmod_gt_zero
%                                     (degenerate ENCODING pmod)
%
% -------------------------------------------------------------------------
% 'pm_dis' — Feedback-onset GLM modulated by the distance (dissimilarity).
% -------------------------------------------------------------------------
%
%   Onset field: flip_time.
%
%   UPDATE    (swap runs, swap_occurred==1, correct):
%     Parametric modulator: distance (row 12).  Trials with NaN excluded.
%   NOSWAP (swap runs, correct): NOUPDATE and POST_SWAP collapsed into one
%     regressor — both are trials where no swap is currently occurring,
%     providing a richer and more stable no-swap baseline.
%   FEEDBACK_TRAIN (training runs): nuisance, no pmod.
%
%   Contrasts (8):
%     UPDATE_base_gt_baseline     — UPDATE feedback vs implicit baseline
%     baseline_gt_UPDATE_base     — reverse
%     UPDATE_pmod_gt_baseline     — distance modulation vs implicit baseline
%     baseline_gt_UPDATE_pmod     — reverse
%     UPDATE_base_gt_NOSWAP_base  — UPDATE vs NOSWAP feedback
%     NOSWAP_base_gt_UPDATE_base  — reverse
%     UPDATE_pmod_gt_NOSWAP_base  — distance modulation vs NOSWAP
%     NOSWAP_base_gt_UPDATE_pmod  — reverse
%
% -------------------------------------------------------------------------
% 'pm_postswap' — Feedback-onset GLM modulated by post-swap search time.
% -------------------------------------------------------------------------
%
%   Onset field: flip_time.
%
%   UPDATE_postsearch (swap runs, swap_occurred==1, correct):
%     Parametric modulator: RT(t+1) + selection_time(t+1), i.e. the total
%     search time of the immediately following POST_SWAP trial (rows 8+9).
%     Rationale: tests whether the neural update signal at the swap event
%     predicts how difficult memory retrieval will be on the next trial.
%     Trials where t+1 search time is NaN are excluded.
%   POST_SWAP  (swap runs, correct): nuisance, no pmod.
%   NOUPDATE   (swap runs, correct): comparison, no pmod.
%   FEEDBACK_TRAIN (training runs): nuisance, no pmod.
%
%   Contrasts (8):
%     UPDATE_postsearch_base_gt_baseline       — main UPDATE effect vs baseline
%     baseline_gt_UPDATE_postsearch_base       — reverse
%     UPDATE_postsearch_pmod_gt_baseline       — search-time modulation vs baseline
%     baseline_gt_UPDATE_postsearch_pmod       — reverse
%     UPDATE_postsearch_base_gt_NOUPDATE_base  — UPDATE vs NOUPDATE
%     NOUPDATE_base_gt_UPDATE_postsearch_base  — reverse
%     UPDATE_postsearch_pmod_gt_NOUPDATE_base  — search-time modulation vs NOUPDATE
%     NOUPDATE_base_gt_UPDATE_postsearch_pmod  — reverse
%
% -------------------------------------------------------------------------
% 'pm_postswap_rt' — Same as pm_postswap but pmod is RT(t+1) only.
% -------------------------------------------------------------------------
%
%   Onset field: flip_time.
%
%   UPDATE_postsearch (swap runs, swap_occurred==1, correct):
%     Parametric modulator: RT(t+1) only (row 8 of the next trial).
%     Rationale: isolates the RT component of post-swap search difficulty,
%     removing the selection-time component present in pm_postswap.
%     Trials where t+1 RT is NaN are excluded.
%   POST_SWAP  (swap runs, correct): nuisance, no pmod.
%   NOUPDATE   (swap runs, correct): comparison, no pmod.
%   FEEDBACK_TRAIN (training runs): nuisance, no pmod.
%
%   Contrasts (8):
%     UPDATE_postsearch_base_gt_baseline       — main UPDATE effect vs baseline
%     baseline_gt_UPDATE_postsearch_base       — reverse
%     UPDATE_postsearch_pmod_gt_baseline       — RT(t+1) modulation vs baseline
%     baseline_gt_UPDATE_postsearch_pmod       — reverse
%     UPDATE_postsearch_base_gt_NOUPDATE_base  — UPDATE vs NOUPDATE
%     NOUPDATE_base_gt_UPDATE_postsearch_base  — reverse
%     UPDATE_postsearch_pmod_gt_NOUPDATE_base  — RT(t+1) modulation vs NOUPDATE
%     NOUPDATE_base_gt_UPDATE_postsearch_pmod  — reverse
%
% -------------------------------------------------------------------------
% 'pm_simV1' | 'pm_simV2' | 'pm_simV4' | 'pm_simIT'
%   — Feedback-onset GLM modulated by visual-area similarity score.
% -------------------------------------------------------------------------
%
%   Onset field: flip_time.
%   Source columns of the trial table (old TSV rows 13–16):
%     similarity_V1, similarity_V2, similarity_V4, similarity_IT
%
%   UPDATE (swap runs, swap_occurred==1, correct):
%     Parametric modulator: similarity score for the respective area.
%     Trials with NaN similarity excluded.
%   NOSWAP (swap runs, correct): NOUPDATE and POST_SWAP collapsed.
%   FEEDBACK_TRAIN (training runs): nuisance, no pmod.
%
%   Contrasts (8, same names as pm_dis):
%     UPDATE_base_gt_baseline
%     baseline_gt_UPDATE_base
%     UPDATE_pmod_gt_baseline     — similarity modulation vs baseline
%     baseline_gt_UPDATE_pmod
%     UPDATE_base_gt_NOSWAP_base
%     NOSWAP_base_gt_UPDATE_base
%     UPDATE_pmod_gt_NOSWAP_base  — similarity modulation vs NOSWAP
%     NOSWAP_base_gt_UPDATE_pmod
%
% -------------------------------------------------------------------------
%
%   'both' (default) — runs all analysis types in sequence:
%                      pm_rt, pm_dis, pm_postswap, pm_postswap_rt,
%                      pm_simV1, pm_simV2, pm_simV4, pm_simIT.
%
% Usage:
%   glm_firstlevel_parametric(subNum, bidsPath)
%   glm_firstlevel_parametric(subNum, bidsPath, 'pm_rt')
%   glm_firstlevel_parametric(subNum, bidsPath, 'pm_dis')
%   glm_firstlevel_parametric(subNum, bidsPath, 'pm_postswap')
%   glm_firstlevel_parametric(subNum, bidsPath, 'both', true)
%
% Inputs:
%   subNum         — subject number (integer) or string label
%   bidsPath       — BIDS root directory
%   analysisType   — 'pm_rt' | 'pm_dis' | 'pm_postswap' | 'pm_postswap_rt'
%                    | 'both' (default)
%   contrasts_only — if true, skip GLM specification and estimation and only
%                    re-run contrasts on existing SPM.mat files.  Useful
%                    after fixing a contrast bug without re-estimating.
%                    Default: false.
%
% Outputs:
%   derivatives/firstlevel/<subLabel>/pm_rt/           — RT-parametric GLM
%   derivatives/firstlevel/<subLabel>/pm_dis/          — Distance-parametric GLM
%   derivatives/firstlevel/<subLabel>/pm_postswap/     — Post-swap search-time GLM
%   derivatives/firstlevel/<subLabel>/pm_postswap_rt/  — Post-swap RT-only GLM
%   derivatives/firstlevel/<subLabel>/pm_simV1/        — V1 similarity GLM
%   derivatives/firstlevel/<subLabel>/pm_simV2/        — V2 similarity GLM
%   derivatives/firstlevel/<subLabel>/pm_simV4/        — V4 similarity GLM
%   derivatives/firstlevel/<subLabel>/pm_simIT/        — IT similarity GLM
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Parse arguments
%% -------------------------------------------------------------------------

% Ensure SPM12 is initialised

if nargin < 3 || isempty(analysisType);   analysisType   = 'both';  end
if nargin < 4 || isempty(contrasts_only); contrasts_only = false;   end

validTypes = {'pm_rt', 'pm_dis', 'pm_postswap', 'pm_postswap_rt', ...
              'pm_simV1', 'pm_simV2', 'pm_simV4', 'pm_simIT', 'both'};
if ~ismember(analysisType, validTypes)
    error('analysisType must be one of: %s.', strjoin(validTypes, ', '));
end

if strcmp(analysisType, 'both')
    analysisTypes = {'pm_rt', 'pm_dis', 'pm_postswap', 'pm_postswap_rt', ...
                     'pm_simV1', 'pm_simV2', 'pm_simV4', 'pm_simIT'};
else
    analysisTypes = {analysisType};
end

%% -------------------------------------------------------------------------
%  Path setup
%% -------------------------------------------------------------------------

thisDir  = fileparts(mfilename('fullpath'));
utilsDir = fullfile(thisDir, '..', 'utils');
if exist(utilsDir, 'dir')
    addpath(utilsDir);
end

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);   % suppress GUI dialogs on headless nodes

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
TR      = 2.0;

trainingRuns = [1, 4];

%% -------------------------------------------------------------------------
%  Discover functional runs
%% -------------------------------------------------------------------------

funcFiles = dir(fullfile(prepDir, 'sra*_bold.nii'));
if isempty(funcFiles)
    warning('No smoothed native-space files (sra*_bold.nii) found.');
end
if isempty(funcFiles)
    error('No functional files found in %s.', prepDir);
end
[~, sortIdx] = sort({funcFiles.name});
funcFiles    = funcFiles(sortIdx);
nRuns        = numel(funcFiles);

rpFiles = dir(fullfile(prepDir, 'rp_a*_bold.txt'));
[~, rpSort] = sort({rpFiles.name});
rpFiles = rpFiles(rpSort);
if numel(rpFiles) ~= nRuns
    warning('Expected %d motion files, found %d.', nRuns, numel(rpFiles));
end

%% -------------------------------------------------------------------------
%  Pre-load all run data
%% -------------------------------------------------------------------------

fprintf('Loading events for %s (%d runs)...\n', subLabel, nRuns);

allEvents   = cell(nRuns, 1);
allScans    = cell(nRuns, 1);
allMotion   = cell(nRuns, 1);
allRunNums  = zeros(nRuns, 1);
allRunTypes = cell(nRuns, 1);   % 'training' | 'swap'
allDisIdx   = cell(nRuns, 1);   % distance (row 12), NaN for training
allSelTime  = cell(nRuns, 1);   % selection_time (row 9), NaN for training
allSimV1    = cell(nRuns, 1);   % similarityV1 (row 13), NaN for training
allSimV2    = cell(nRuns, 1);   % similarityV2 (row 14), NaN for training
allSimV4    = cell(nRuns, 1);   % similarityV4 (row 15), NaN for training
allSimIT    = cell(nRuns, 1);   % similarityIT (row 16), NaN for training

for r = 1:nRuns
    funcPath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    V        = spm_vol(funcPath);
    nVols    = numel(V);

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

    if ismember(runNum, trainingRuns)
        runType = 'training';
    else
        runType = 'swap';
    end
    allRunTypes{r} = runType;

    % Events and modulators from the cleaned trial table
    % (derivatives/trials/<sub>/), by column name:
    %   selection_time            (pm_postswap: RT(t+1) + selection_time(t+1))
    %   similarity_V1/V2/V4/IT    (pm_simV1 ... pm_simIT; swap trials only)
    % The dissimilarity index used by pm_dis is not carried over (it is 0
    % throughout the raw data); pm_dis is not part of the Methods.
    allEvents{r} = load_trials(bidsPath, subLabel, runNum);
    fprintf('  Run %02d (%s): %d trials\n', runNum, runType, allEvents{r}.n_trials);

    if strcmp(runType, 'swap')
        ev = allEvents{r};
        nT = ev.n_trials;
        allDisIdx{r}  = nan(nT, 1);
        allSelTime{r} = ev.selection_time;
        allSimV1{r}   = ev.similarity_V1;
        allSimV2{r}   = ev.similarity_V2;
        allSimV4{r}   = ev.similarity_V4;
        allSimIT{r}   = ev.similarity_IT;
    else
        nT = allEvents{r}.n_trials;
        allDisIdx{r}  = nan(nT, 1);
        allSelTime{r} = nan(nT, 1);
        allSimV1{r}   = nan(nT, 1);
        allSimV2{r}   = nan(nT, 1);
        allSimV4{r}   = nan(nT, 1);
        allSimIT{r}   = nan(nT, 1);
    end

    % Motion regressors
    if r <= numel(rpFiles)
        rpPath       = fullfile(rpFiles(r).folder, rpFiles(r).name);
        allMotion{r} = load(rpPath);
    end
end

%% -------------------------------------------------------------------------
%  Run each analysis type
%% -------------------------------------------------------------------------

for aIdx = 1:numel(analysisTypes)
    aType  = analysisTypes{aIdx};
    outDir = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', subLabel, aType);
    if ~exist(outDir, 'dir'); mkdir(outDir); end

    fprintf('\n=== %s parametric GLM for %s ===\n', upper(aType), subLabel);

    %----------------------------------------------------------------------
    %  GLM specification
    %----------------------------------------------------------------------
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

        switch aType
            case 'pm_rt'
                glmSpec.sess(r).cond = build_pm_rt_conditions( ...
                    allEvents{r}, allRunTypes{r});
            case 'pm_dis'
                glmSpec.sess(r).cond = build_pm_dis_conditions( ...
                    allEvents{r}, allDisIdx{r}, allRunTypes{r});
            case 'pm_postswap'
                glmSpec.sess(r).cond = build_pm_postswap_conditions( ...
                    allEvents{r}, allSelTime{r}, allRunTypes{r});
            case 'pm_postswap_rt'
                glmSpec.sess(r).cond = build_pm_postswap_rt_conditions( ...
                    allEvents{r}, allRunTypes{r});
            case 'pm_simV1'
                glmSpec.sess(r).cond = build_pm_sim_conditions( ...
                    allEvents{r}, allSimV1{r}, 'V1', allRunTypes{r});
            case 'pm_simV2'
                glmSpec.sess(r).cond = build_pm_sim_conditions( ...
                    allEvents{r}, allSimV2{r}, 'V2', allRunTypes{r});
            case 'pm_simV4'
                glmSpec.sess(r).cond = build_pm_sim_conditions( ...
                    allEvents{r}, allSimV4{r}, 'V4', allRunTypes{r});
            case 'pm_simIT'
                glmSpec.sess(r).cond = build_pm_sim_conditions( ...
                    allEvents{r}, allSimIT{r}, 'IT', allRunTypes{r});
        end

        % Motion regressors (6 columns)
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
        if ~exist(spmMatFile, 'file')
            error('contrasts_only=true but no SPM.mat found at %s.\nRun without contrasts_only first.', outDir);
        end
        fprintf('contrasts_only: skipping specification and estimation.\n');
    else
        fprintf('Specifying GLM...\n');
        if exist(spmMatFile, 'file'); delete(spmMatFile); end   % avoid overwrite prompt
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

    fprintf('Setting up contrasts...\n');
    load(spmMatFile, 'SPM'); %#ok<LOAD>
    switch aType
        case 'pm_rt';          contrasts = define_pm_rt_contrasts(SPM);
        case 'pm_dis';         contrasts = define_pm_dis_contrasts(SPM);
        case 'pm_postswap';    contrasts = define_pm_postswap_contrasts(SPM);
        case 'pm_postswap_rt'; contrasts = define_pm_postswap_rt_contrasts(SPM);
        case 'pm_simV1';       contrasts = define_pm_sim_contrasts(SPM, 'V1');
        case 'pm_simV2';       contrasts = define_pm_sim_contrasts(SPM, 'V2');
        case 'pm_simV4';       contrasts = define_pm_sim_contrasts(SPM, 'V4');
        case 'pm_simIT';       contrasts = define_pm_sim_contrasts(SPM, 'IT');
    end

    if isempty(contrasts)
        fprintf('  No estimable contrasts (UPDATE condition absent for all runs) — skipping contrast step.\n');
    else
        conJob = {};
        conJob{1}.spm.stats.con.spmmat  = {spmMatFile};
        conJob{1}.spm.stats.con.consess = contrasts;
        conJob{1}.spm.stats.con.delete  = 1;
        spm_jobman('run', conJob);
    end

    fprintf('GLM complete: %s\n', outDir);
end

end  % function glm_firstlevel_parametric


%% =========================================================================
%  Condition builder — pm_rt
%% =========================================================================

function cond = build_pm_rt_conditions(events, runType)
% Build SPM condition struct for the RT-parametric analysis.
%
% Training run → ENCODING condition (pmod = constant 3).
% Swap run     → RECALL condition (pmod = RT, correct trials only).
%
% Column layout produced (Bf = 3 basis functions, 1 pmod → 6 cols/condition):
%   1: RECALL/ENCODING canonical HRF         (base)
%   2: RECALL/ENCODING temporal derivative
%   3: RECALL/ENCODING dispersion derivative
%   4: RECALL×RT / ENCODING×3 canonical HRF  (pmod)
%   5: pmod temporal derivative
%   6: pmod dispersion derivative

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});

if strcmp(runType, 'training')
    % ---- ENCODING -------------------------------------------------------
    nT = events.n_trials;
    cond(1).name     = 'ENCODING';
    cond(1).onset    = events.cue_onset_time;
    cond(1).duration = zeros(nT, 1);
    cond(1).tmod     = 0;
    % Constant pmod = 3 (represents 3-second encoding exposure).
    % SPM will mean-centre this to a zero vector, making the pmod column
    % degenerate with the base regressor.  The pmod contrast effectively
    % becomes RECALL_pmod > 0 (see header note).
    cond(1).pmod(1).name  = 'EncDuration';
    cond(1).pmod(1).param = repmat(3, nT, 1);
    cond(1).pmod(1).poly  = 1;
    cond(1).orth     = 1;
    fprintf('  ENCODING: %d trials (training cue onsets, pmod = 3 constant)\n', nT);

else
    % ---- RECALL ---------------------------------------------------------
    % All correct swap-run trials with a valid RT, regardless of trial type
    % (UPDATE, NOUPDATE, POST_SWAP are collapsed into one RECALL regressor).
    correct  = events.accuracy == 1;
    valid_rt = ~isnan(events.rt);
    idx      = correct & valid_rt;

    nValid = sum(idx);
    if nValid == 0
        fprintf('  RECALL: 0 valid trials — no correct responses with RT.\n');
        return;
    end

    cond(1).name     = 'RECALL';
    cond(1).onset    = events.cue_onset_time(idx);
    cond(1).duration = zeros(nValid, 1);
    cond(1).tmod     = 0;
    cond(1).pmod(1).name  = 'RT';
    cond(1).pmod(1).param = events.rt(idx);
    cond(1).pmod(1).poly  = 1;
    cond(1).orth     = 1;

    fprintf('  RECALL: %d trials (correct, RT %.3f – %.3f s, mean %.3f s)\n', ...
        nValid, min(events.rt(idx)), max(events.rt(idx)), mean(events.rt(idx)));
    fprintf('    UPDATE=%d  NOUPDATE=%d  POST_SWAP=%d\n', ...
        sum(strcmp(events.trial_type(idx), 'UPDATE')), ...
        sum(strcmp(events.trial_type(idx), 'NOUPDATE')), ...
        sum(strcmp(events.trial_type(idx), 'POST_SWAP')));
end
end


%% =========================================================================
%  Condition builder — pm_dis
%% =========================================================================

function cond = build_pm_dis_conditions(events, disIndex, runType)
% Build SPM condition struct for the dissimilarity-index-parametric analysis.
%
% Swap run: UPDATE (with dissimilarity pmod) + POST_SWAP + NOUPDATE (nuisance).
% Training run: FEEDBACK_TRAIN (nuisance).
%
% Only correctly answered trials (accuracy == 1) are included in all
% conditions. Training trials have NaN accuracy and are always included.
%
% Dissimilarity index (disIndex) is read from row 9 of the TSV
% (Onset_files_coding.txt). Trials where disIndex is NaN are excluded
% from the UPDATE condition.
%
% Column layout for UPDATE (1 pmod, Bf=3):
%   1–3: UPDATE base (canonical + 2 derivs)
%   4–6: UPDATE × DissimilarityIdx (canonical + 2 derivs)
% Column layout for POST_SWAP / NOUPDATE / FEEDBACK_TRAIN (no pmod, Bf=3):
%   1–3: condition base (canonical + 2 derivs)

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});

emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    % ---- FEEDBACK_TRAIN (nuisance) --------------------------------------
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = zeros(nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

% Swap run
correct  = events.accuracy == 1;

% ---- UPDATE with dissimilarity pmod ------------------------------------
updateMask = strcmp(events.trial_type, 'UPDATE') & correct & ~isnan(disIndex);
nU = sum(updateMask);

if nU > 0
    cond(end+1).name     = 'UPDATE';
    cond(end).onset      = events.flip_time(updateMask);
    cond(end).duration   = zeros(nU, 1);
    cond(end).tmod       = 0;
    cond(end).pmod(1).name  = 'DissimilarityIdx';
    cond(end).pmod(1).param = disIndex(updateMask);
    cond(end).pmod(1).poly  = 1;
    cond(end).orth       = 1;
    fprintf('  UPDATE: %d events (pmod dissimilarity = %.3f – %.3f, mean %.3f)\n', ...
        nU, min(disIndex(updateMask)), max(disIndex(updateMask)), ...
        mean(disIndex(updateMask)));
else
    fprintf('  UPDATE: 0 valid events.\n');
end

% ---- NOSWAP: NOUPDATE + POST_SWAP collapsed into one regressor ----------
% Both are trials where no swap is currently occurring. Collapsing them
% gives a richer, more stable baseline for the UPDATE contrasts.
noupMask  = strcmp(events.trial_type, 'NOUPDATE')  & correct;
pswapMask = strcmp(events.trial_type, 'POST_SWAP') & correct;
noswapMask = noupMask | pswapMask;
nNS = sum(noswapMask);
if nNS > 0
    % Sort onsets chronologically (they come from two conditions)
    noswapOnsets = sort(events.flip_time(noswapMask));
    cond(end+1).name     = 'NOSWAP';
    cond(end).onset      = noswapOnsets;
    cond(end).duration   = zeros(nNS, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  NOSWAP (NOUPDATE=%d + POST_SWAP=%d = %d events)\n', ...
        sum(noupMask), sum(pswapMask), nNS);
end
end


%% =========================================================================
%  Contrast builder — pm_rt
%% =========================================================================

function contrasts = define_pm_rt_contrasts(SPM)
% T-contrasts for the RT-parametric GLM.
%
% With HRF derivatives [1,1] and 1 pmod per condition (Bf=3):
%   Each condition occupies Bf*(1+nPmod) = 6 columns.
%   Within each condition block:
%     cols 1–3 : base (canonical, temporal deriv, dispersion deriv)
%     cols 4–6 : pmod (canonical, temporal deriv, dispersion deriv)
%
% The ENCODING pmod canonical column (col 4 in its block) will be a zero
% column because the constant pmod=3 is mean-centred to 0 by SPM.
% Contrast RECALL_pmod_gt_ENCODING_pmod therefore effectively tests
% RECALL_pmod_gt_zero.
%
% Cross-session logic: RECALL columns come from swap runs (2,3,5,6);
% ENCODING columns come from training runs (1,4).  Normalised weights
% (±1/N) ensure equal influence regardless of run count.

nBf  = 3;   % canonical + temporal + dispersion

nCols = size(SPM.xX.X, 2);

recallBaseCols  = [];   % canonical base col for RECALL across sessions
recallPmodCols  = [];   % canonical pmod col for RECALL across sessions
encodBaseCols   = [];   % canonical base col for ENCODING across sessions
encodPmodCols   = [];   % canonical pmod col for ENCODING across sessions

for r = 1:numel(SPM.Sess)
    colOffset   = SPM.Sess(r).col(1) - 1;   % 0-based session offset in design matrix
    withinSess  = 0;                          % running column count within session

    for k = 1:numel(SPM.Sess(r).U)
        condName  = SPM.Sess(r).U(k).name{1};
        nNames    = numel(SPM.Sess(r).U(k).name);   % 1 (base) + nPmods
        nColsCond = nBf * nNames;                    % total cols for this condition

        baseCanonCol = colOffset + withinSess + 1;   % first (canonical) of base block
        pmodCanonCol = colOffset + withinSess + nBf + 1;  % first of pmod block

        switch condName
            case 'RECALL'
                recallBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    recallPmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
            case 'ENCODING'
                encodBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    encodPmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
        end

        withinSess = withinSess + nColsCond;
    end
end

% --- Helper: normalised weight vectors -----------------------------------
mkCon = @(posIdx, negIdx) make_contrast_vec(nCols, posIdx, negIdx);

% 1. RECALL_pmod > 0 (RT modulation during recall vs implicit baseline)
con1 = mkCon(recallPmodCols, []);

% 2. 0 > RECALL_pmod (negative RT modulation)
con2 = -con1;

% 3. RECALL base > ENCODING base (cross-session mean activation)
con3 = mkCon(recallBaseCols, encodBaseCols);

% 4. ENCODING base > RECALL base
con4 = -con3;

% 5. RECALL_pmod > ENCODING_pmod (cross-session pmod comparison;
%    reduces to RECALL_pmod > 0 because encoding pmod is degenerate after
%    SPM mean-centres the constant pmod=3 to a zero column — placing any
%    non-zero weight on encodPmodCols makes the contrast non-estimable)
con5 = mkCon(recallPmodCols, []);

contrasts = {};
contrasts{end+1} = tcon_entry('RECALL_pmod_gt_zero',          con1);
contrasts{end+1} = tcon_entry('zero_gt_RECALL_pmod',          con2);
contrasts{end+1} = tcon_entry('RECALL_base_gt_ENCODING_base', con3);
contrasts{end+1} = tcon_entry('ENCODING_base_gt_RECALL_base', con4);
contrasts{end+1} = tcon_entry('RECALL_pmod_gt_ENCODING_pmod', con5);

report_contrast_cols('RECALL_pmod', recallPmodCols);
report_contrast_cols('ENCODING_pmod', encodPmodCols);
report_contrast_cols('RECALL_base', recallBaseCols);
report_contrast_cols('ENCODING_base', encodBaseCols);
end


%% =========================================================================
%  Contrast builder — pm_dis
%% =========================================================================

function contrasts = define_pm_dis_contrasts(SPM)
% T-contrasts for the dissimilarity-index-parametric GLM.
%
% With HRF derivatives [1,1]:
%   UPDATE has 1 pmod → Bf*(1+1) = 6 columns.
%   POST_SWAP / NOUPDATE / FEEDBACK_TRAIN have 0 pmods → 3 columns each.
%
% Contrasts:
%   UPDATE_base_gt_baseline      — UPDATE feedback > implicit baseline
%   UPDATE_pmod_gt_baseline      — dissimilarity modulation > implicit baseline
%   UPDATE_base_gt_NOUPDATE_base — UPDATE feedback > NOUPDATE feedback
%   UPDATE_pmod_gt_NOUPDATE_base — dissimilarity modulation > NOUPDATE feedback

nBf = 3;
nCols = size(SPM.xX.X, 2);

updateBaseCols = [];
updatePmodCols = [];
noswapBaseCols = [];

for r = 1:numel(SPM.Sess)
    colOffset  = SPM.Sess(r).col(1) - 1;
    withinSess = 0;

    for k = 1:numel(SPM.Sess(r).U)
        condName  = SPM.Sess(r).U(k).name{1};
        nNames    = numel(SPM.Sess(r).U(k).name);
        nColsCond = nBf * nNames;

        baseCanonCol = colOffset + withinSess + 1;
        pmodCanonCol = colOffset + withinSess + nBf + 1;

        switch condName
            case 'UPDATE'
                updateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    updatePmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
            case 'NOSWAP'
                noswapBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
        end

        withinSess = withinSess + nColsCond;
    end
end

report_contrast_cols('UPDATE_base', updateBaseCols);
report_contrast_cols('UPDATE_pmod', updatePmodCols);
report_contrast_cols('NOSWAP_base', noswapBaseCols);

% Guard: if UPDATE never appeared (e.g. all similarity scores NaN for this
% subject), all UPDATE-involving contrasts would be zero or degenerate and
% cause spm_FcUtil to crash.  Return empty to signal the caller to skip.
if isempty(updateBaseCols)
    warning('define_pm_dis_contrasts: no UPDATE columns found — returning empty contrasts.');
    contrasts = {};
    return;
end

mkCon = @(posIdx, negIdx) make_contrast_vec(nCols, posIdx, negIdx);

con_base     = mkCon(updateBaseCols, []);
con_pmod     = mkCon(updatePmodCols, []);
con_base_nos = mkCon(updateBaseCols, noswapBaseCols);
con_pmod_nos = mkCon(updatePmodCols, noswapBaseCols);

contrasts = {};
contrasts{end+1} = tcon_entry('UPDATE_base_gt_baseline',      con_base);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_base',     -con_base);
contrasts{end+1} = tcon_entry('UPDATE_pmod_gt_baseline',      con_pmod);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_pmod',     -con_pmod);
contrasts{end+1} = tcon_entry('UPDATE_base_gt_NOSWAP_base',   con_base_nos);
contrasts{end+1} = tcon_entry('NOSWAP_base_gt_UPDATE_base',  -con_base_nos);
contrasts{end+1} = tcon_entry('UPDATE_pmod_gt_NOSWAP_base',   con_pmod_nos);
contrasts{end+1} = tcon_entry('NOSWAP_base_gt_UPDATE_pmod',  -con_pmod_nos);
end


%% =========================================================================
%  Contrast builder — pm_simV1 / pm_simV2 / pm_simV4 / pm_simIT
%% =========================================================================

function contrasts = define_pm_sim_contrasts(SPM, areaName)
% T-contrasts for a similarity-score-parametric GLM.
%
% Identical structure to define_pm_dis_contrasts but the pmod contrast
% names include the area label (e.g. UPDATE_simV1_pmod_gt_baseline) so
% the SPM.mat files are self-documenting and the second-level script can
% find the right images by name across all four areas.
%
% Returns {} if no UPDATE columns are found (all similarity scores were
% NaN for this subject), which causes the caller to skip the contrast step.

nBf   = 3;
nCols = size(SPM.xX.X, 2);

updateBaseCols = [];
updatePmodCols = [];
noswapBaseCols = [];

for r = 1:numel(SPM.Sess)
    colOffset  = SPM.Sess(r).col(1) - 1;
    withinSess = 0;
    for k = 1:numel(SPM.Sess(r).U)
        condName  = SPM.Sess(r).U(k).name{1};
        nNames    = numel(SPM.Sess(r).U(k).name);
        nColsCond = nBf * nNames;

        baseCanonCol = colOffset + withinSess + 1;
        pmodCanonCol = colOffset + withinSess + nBf + 1;

        switch condName
            case 'UPDATE'
                updateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    updatePmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
            case 'NOSWAP'
                noswapBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
        end

        withinSess = withinSess + nColsCond;
    end
end

report_contrast_cols('UPDATE_base',  updateBaseCols);
report_contrast_cols(['UPDATE_sim' areaName '_pmod'], updatePmodCols);
report_contrast_cols('NOSWAP_base', noswapBaseCols);

if isempty(updateBaseCols)
    warning('define_pm_sim_contrasts (%s): no UPDATE columns found — returning empty contrasts.', areaName);
    contrasts = {};
    return;
end

mkCon = @(posIdx, negIdx) make_contrast_vec(nCols, posIdx, negIdx);

con_base     = mkCon(updateBaseCols, []);
con_pmod     = mkCon(updatePmodCols, []);
con_base_nos = mkCon(updateBaseCols, noswapBaseCols);
con_pmod_nos = mkCon(updatePmodCols, noswapBaseCols);

% Base contrasts: same names as pm_dis (no pmod label needed)
% Pmod contrasts: area label inserted so names are unique across GLMs
p = areaName;   % shorthand
contrasts = {};
contrasts{end+1} = tcon_entry('UPDATE_base_gt_baseline',              con_base);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_base',             -con_base);
contrasts{end+1} = tcon_entry(['UPDATE_sim' p '_pmod_gt_baseline'],   con_pmod);
contrasts{end+1} = tcon_entry(['baseline_gt_UPDATE_sim' p '_pmod'],  -con_pmod);
contrasts{end+1} = tcon_entry('UPDATE_base_gt_NOSWAP_base',           con_base_nos);
contrasts{end+1} = tcon_entry('NOSWAP_base_gt_UPDATE_base',          -con_base_nos);
contrasts{end+1} = tcon_entry(['UPDATE_sim' p '_pmod_gt_NOSWAP_base'], con_pmod_nos);
contrasts{end+1} = tcon_entry(['NOSWAP_base_gt_UPDATE_sim' p '_pmod'],-con_pmod_nos);
end


%% =========================================================================
%  Shared utility: build normalised contrast vector
%% =========================================================================

function cv = make_contrast_vec(nCols, posIdx, negIdx)
% Build a contrast vector of length nCols with normalised ±1/N weights.
% posIdx and negIdx are vectors of 1-based column indices.
cv = zeros(1, nCols);
if ~isempty(posIdx)
    cv(posIdx) =  1 / numel(posIdx);
end
if ~isempty(negIdx)
    cv(negIdx) = -1 / numel(negIdx);
end
end


%% =========================================================================
%  Shared utility: assemble SPM T-contrast entry
%% =========================================================================

function entry = tcon_entry(name, convec)
entry.tcon.name    = name;
entry.tcon.convec  = convec;
entry.tcon.sessrep = 'none';
end


%% =========================================================================
%  Shared utility: report contrast column indices for diagnostics
%% =========================================================================

function report_contrast_cols(label, cols)
if isempty(cols)
    fprintf('  [contrast] %s: no columns found\n', label);
else
    fprintf('  [contrast] %s: %d columns — [%s]\n', label, numel(cols), ...
        num2str(cols));
end
end


%% =========================================================================
%  Condition builder — pm_postswap
%% =========================================================================

function cond = build_pm_postswap_conditions(events, selTime, runType)
% Build SPM condition struct for the post-swap search-time parametric GLM.
%
% Swap run:
%   UPDATE_postsearch — correctly answered swap trials (swap_occurred==1),
%     onset = flip_time(t), pmod = RT(t+1) + selection_time(t+1), i.e.
%     the total search time of the immediately following POST_SWAP trial.
%     Trials where the t+1 search time is NaN are excluded.
%   POST_SWAP  — nuisance, correct trials, flip_time onset, no pmod.
%   NOUPDATE   — comparison condition, correct trials, flip_time onset, no pmod.
%
% Training run:
%   FEEDBACK_TRAIN — nuisance, flip_time onset, no pmod.

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = zeros(nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

% Swap run
correct   = events.accuracy == 1;
nT        = events.n_trials;

% For each trial, look ahead one step within the same run to get the
% POST_SWAP search time: RT(t+1) + selection_time(t+1).
% The POST_SWAP trial immediately follows each UPDATE (swap_occurred==1).
postswapST = nan(nT, 1);
for i = 1:nT - 1
    if strcmp(events.trial_type{i}, 'UPDATE') && correct(i) && events.swap_occurred(i)
        nextRT  = events.rt(i + 1);
        nextST  = selTime(i + 1);
        if ~isnan(nextRT) && ~isnan(nextST)
            postswapST(i) = nextRT + nextST;
        end
    end
end

% ---- UPDATE_postsearch — swap, correct, valid post-swap search time ----
updateMask = strcmp(events.trial_type, 'UPDATE') & correct & ...
             logical(events.swap_occurred) & ~isnan(postswapST);
nU = sum(updateMask);

if nU > 0
    cond(end+1).name             = 'UPDATE_postsearch';
    cond(end).onset              = events.flip_time(updateMask);
    cond(end).duration           = zeros(nU, 1);
    cond(end).tmod               = 0;
    cond(end).pmod(1).name       = 'PostSwapSearchTime';
    cond(end).pmod(1).param      = postswapST(updateMask);
    cond(end).pmod(1).poly       = 1;
    cond(end).orth               = 1;
    fprintf('  UPDATE_postsearch: %d events (pmod %.3f – %.3f s, mean %.3f s)\n', ...
        nU, min(postswapST(updateMask)), max(postswapST(updateMask)), ...
        mean(postswapST(updateMask)));
else
    fprintf('  UPDATE_postsearch: 0 valid events.\n');
end

% ---- POST_SWAP (nuisance) -----------------------------------------------
pswapMask = strcmp(events.trial_type, 'POST_SWAP') & correct;
nP = sum(pswapMask);
if nP > 0
    cond(end+1).name     = 'POST_SWAP';
    cond(end).onset      = events.flip_time(pswapMask);
    cond(end).duration   = zeros(nP, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  POST_SWAP (nuisance): %d events\n', nP);
end

% ---- NOUPDATE (comparison) ----------------------------------------------
noupMask = strcmp(events.trial_type, 'NOUPDATE') & correct;
nN = sum(noupMask);
if nN > 0
    cond(end+1).name     = 'NOUPDATE';
    cond(end).onset      = events.flip_time(noupMask);
    cond(end).duration   = zeros(nN, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  NOUPDATE (comparison): %d events\n', nN);
end
end


%% =========================================================================
%  Contrast builder — pm_postswap
%% =========================================================================

function contrasts = define_pm_postswap_contrasts(SPM)
% T-contrasts for the post-swap search-time parametric GLM.
%
% UPDATE_postsearch has 1 pmod → Bf*(1+1) = 6 columns.
% POST_SWAP / NOUPDATE / FEEDBACK_TRAIN have 0 pmods → 3 columns each.

nBf   = 3;
nCols = size(SPM.xX.X, 2);

updateBaseCols   = [];
updatePmodCols   = [];
noupdateBaseCols = [];

for r = 1:numel(SPM.Sess)
    colOffset  = SPM.Sess(r).col(1) - 1;
    withinSess = 0;

    for k = 1:numel(SPM.Sess(r).U)
        condName     = SPM.Sess(r).U(k).name{1};
        nNames       = numel(SPM.Sess(r).U(k).name);
        nColsCond    = nBf * nNames;
        baseCanonCol = colOffset + withinSess + 1;
        pmodCanonCol = colOffset + withinSess + nBf + 1;

        switch condName
            case 'UPDATE_postsearch'
                updateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    updatePmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
            case 'NOUPDATE'
                noupdateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
        end

        withinSess = withinSess + nColsCond;
    end
end

mkCon = @(posIdx, negIdx) make_contrast_vec(nCols, posIdx, negIdx);

con_base     = mkCon(updateBaseCols,   []);
con_pmod     = mkCon(updatePmodCols,   []);
con_base_nou = mkCon(updateBaseCols,   noupdateBaseCols);
con_pmod_nou = mkCon(updatePmodCols,   noupdateBaseCols);

contrasts = {};
contrasts{end+1} = tcon_entry('UPDATE_postsearch_base_gt_baseline',       con_base);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_postsearch_base',      -con_base);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_pmod_gt_baseline',       con_pmod);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_postsearch_pmod',      -con_pmod);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_base_gt_NOUPDATE_base',  con_base_nou);
contrasts{end+1} = tcon_entry('NOUPDATE_base_gt_UPDATE_postsearch_base', -con_base_nou);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_pmod_gt_NOUPDATE_base',  con_pmod_nou);
contrasts{end+1} = tcon_entry('NOUPDATE_base_gt_UPDATE_postsearch_pmod', -con_pmod_nou);

report_contrast_cols('UPDATE_postsearch_base', updateBaseCols);
report_contrast_cols('UPDATE_postsearch_pmod', updatePmodCols);
report_contrast_cols('NOUPDATE_base',          noupdateBaseCols);
end  % define_pm_postswap_rt_contrasts


%% =========================================================================
%  Condition builder — pm_simV1 / pm_simV2 / pm_simV4 / pm_simIT
%% =========================================================================

function cond = build_pm_sim_conditions(events, simVals, areaName, runType)
% Build SPM condition struct for a similarity-score-parametric GLM.
%
% Identical structure to build_pm_dis_conditions but the parametric
% modulator for UPDATE is the similarity score from the specified visual
% area rather than the dissimilarity index.
%
% Inputs:
%   events   — event struct from load_trials
%   simVals  — similarity scores (row 13–16 of TSV depending on area)
%   areaName — 'V1' | 'V2' | 'V4' | 'IT'  (used for pmod name & logging)
%   runType  — 'training' | 'swap'
%
% Swap run:
%   UPDATE (swap_occurred==1, correct, non-NaN simVal): pmod = simVal.
%   NOSWAP (NOUPDATE + POST_SWAP collapsed): nuisance, no pmod.
%
% Training run:
%   FEEDBACK_TRAIN: nuisance, no pmod.

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = zeros(nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

% Swap run
correct = events.accuracy == 1;

% ---- UPDATE with similarity pmod ----------------------------------------
updateMask = strcmp(events.trial_type, 'UPDATE') & correct & ~isnan(simVals);
nU = sum(updateMask);

if nU > 0
    cond(end+1).name          = 'UPDATE';
    cond(end).onset           = events.flip_time(updateMask);
    cond(end).duration        = zeros(nU, 1);
    cond(end).tmod            = 0;
    cond(end).pmod(1).name    = ['Similarity' areaName];
    cond(end).pmod(1).param   = simVals(updateMask);
    cond(end).pmod(1).poly    = 1;
    cond(end).orth            = 1;
    fprintf('  UPDATE: %d events (pmod Similarity%s = %.3f – %.3f, mean %.3f)\n', ...
        nU, areaName, min(simVals(updateMask)), max(simVals(updateMask)), ...
        mean(simVals(updateMask)));
else
    fprintf('  UPDATE: 0 valid events.\n');
end

% ---- NOSWAP: NOUPDATE + POST_SWAP collapsed -----------------------------
noupMask   = strcmp(events.trial_type, 'NOUPDATE')  & correct;
pswapMask  = strcmp(events.trial_type, 'POST_SWAP') & correct;
noswapMask = noupMask | pswapMask;
nNS = sum(noswapMask);
if nNS > 0
    noswapOnsets = sort(events.flip_time(noswapMask));
    cond(end+1).name     = 'NOSWAP';
    cond(end).onset      = noswapOnsets;
    cond(end).duration   = zeros(nNS, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  NOSWAP (NOUPDATE=%d + POST_SWAP=%d = %d events)\n', ...
        sum(noupMask), sum(pswapMask), nNS);
end
end  % build_pm_sim_conditions



%% =========================================================================
%  Condition builder — pm_postswap_rt
%% =========================================================================

function cond = build_pm_postswap_rt_conditions(events, runType)
% Build SPM condition struct for the post-swap RT-only parametric GLM.
%
% Identical to build_pm_postswap_conditions except the parametric modulator
% is RT(t+1) alone (row 8), not RT(t+1) + selection_time(t+1).
%
% Swap run:
%   UPDATE_postsearch — correctly answered swap trials (swap_occurred==1),
%     onset = flip_time(t), pmod = RT(t+1).
%     Trials where t+1 RT is NaN are excluded.
%   POST_SWAP  — nuisance, correct trials, flip_time onset, no pmod.
%   NOUPDATE   — comparison condition, correct trials, flip_time onset, no pmod.
%
% Training run:
%   FEEDBACK_TRAIN — nuisance, flip_time onset, no pmod.

cond = struct('name', {}, 'onset', {}, 'duration', {}, ...
              'tmod', {}, 'pmod', {}, 'orth', {});
emptyPmod = struct('name', {}, 'param', {}, 'poly', {});

if strcmp(runType, 'training')
    nT = events.n_trials;
    cond(1).name     = 'FEEDBACK_TRAIN';
    cond(1).onset    = events.flip_time;
    cond(1).duration = zeros(nT, 1);
    cond(1).tmod     = 0;
    cond(1).pmod     = emptyPmod;
    cond(1).orth     = 1;
    fprintf('  FEEDBACK_TRAIN (nuisance): %d events\n', nT);
    return;
end

% Swap run
correct = events.accuracy == 1;
nT      = events.n_trials;

% Look ahead one trial to get RT(t+1) for each UPDATE swap trial.
postswapRT = nan(nT, 1);
for i = 1:nT - 1
    if strcmp(events.trial_type{i}, 'UPDATE') && correct(i) && events.swap_occurred(i)
        nextRT = events.rt(i + 1);
        if ~isnan(nextRT)
            postswapRT(i) = nextRT;
        end
    end
end

% ---- UPDATE_postsearch — swap, correct, valid RT(t+1) ------------------
updateMask = strcmp(events.trial_type, 'UPDATE') & correct & ...
             logical(events.swap_occurred) & ~isnan(postswapRT);
nU = sum(updateMask);

if nU > 0
    cond(end+1).name             = 'UPDATE_postsearch';
    cond(end).onset              = events.flip_time(updateMask);
    cond(end).duration           = zeros(nU, 1);
    cond(end).tmod               = 0;
    cond(end).pmod(1).name       = 'PostSwapRT';
    cond(end).pmod(1).param      = postswapRT(updateMask);
    cond(end).pmod(1).poly       = 1;
    cond(end).orth               = 1;
    fprintf('  UPDATE_postsearch: %d events (pmod RT(t+1) = %.3f – %.3f s, mean %.3f s)\n', ...
        nU, min(postswapRT(updateMask)), max(postswapRT(updateMask)), ...
        mean(postswapRT(updateMask)));
else
    fprintf('  UPDATE_postsearch: 0 valid events.\n');
end

% ---- POST_SWAP (nuisance) -----------------------------------------------
pswapMask = strcmp(events.trial_type, 'POST_SWAP') & correct;
nP = sum(pswapMask);
if nP > 0
    cond(end+1).name     = 'POST_SWAP';
    cond(end).onset      = events.flip_time(pswapMask);
    cond(end).duration   = zeros(nP, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  POST_SWAP (nuisance): %d events\n', nP);
end

% ---- NOUPDATE (comparison) ----------------------------------------------
noupMask = strcmp(events.trial_type, 'NOUPDATE') & correct;
nN = sum(noupMask);
if nN > 0
    cond(end+1).name     = 'NOUPDATE';
    cond(end).onset      = events.flip_time(noupMask);
    cond(end).duration   = zeros(nN, 1);
    cond(end).tmod       = 0;
    cond(end).pmod       = emptyPmod;
    cond(end).orth       = 1;
    fprintf('  NOUPDATE (comparison): %d events\n', nN);
end
end


%% =========================================================================
%  Contrast builder — pm_postswap_rt
%% =========================================================================

function contrasts = define_pm_postswap_rt_contrasts(SPM)
% T-contrasts for the post-swap RT-only parametric GLM.
%
% Identical structure to define_pm_postswap_contrasts.
% UPDATE_postsearch has 1 pmod (PostSwapRT) → Bf*(1+1) = 6 columns.
% POST_SWAP / NOUPDATE / FEEDBACK_TRAIN have 0 pmods → 3 columns each.

nBf   = 3;
nCols = size(SPM.xX.X, 2);

updateBaseCols   = [];
updatePmodCols   = [];
noupdateBaseCols = [];

for r = 1:numel(SPM.Sess)
    colOffset  = SPM.Sess(r).col(1) - 1;
    withinSess = 0;

    for k = 1:numel(SPM.Sess(r).U)
        condName     = SPM.Sess(r).U(k).name{1};
        nNames       = numel(SPM.Sess(r).U(k).name);
        nColsCond    = nBf * nNames;
        baseCanonCol = colOffset + withinSess + 1;
        pmodCanonCol = colOffset + withinSess + nBf + 1;

        switch condName
            case 'UPDATE_postsearch'
                updateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
                if nNames >= 2
                    updatePmodCols(end+1) = pmodCanonCol; %#ok<AGROW>
                end
            case 'NOUPDATE'
                noupdateBaseCols(end+1) = baseCanonCol; %#ok<AGROW>
        end

        withinSess = withinSess + nColsCond;
    end
end

mkCon = @(posIdx, negIdx) make_contrast_vec(nCols, posIdx, negIdx);

con_base     = mkCon(updateBaseCols,   []);
con_pmod     = mkCon(updatePmodCols,   []);
con_base_nou = mkCon(updateBaseCols,   noupdateBaseCols);
con_pmod_nou = mkCon(updatePmodCols,   noupdateBaseCols);

contrasts = {};
contrasts{end+1} = tcon_entry('UPDATE_postsearch_base_gt_baseline',       con_base);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_postsearch_base',      -con_base);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_pmod_gt_baseline',       con_pmod);
contrasts{end+1} = tcon_entry('baseline_gt_UPDATE_postsearch_pmod',      -con_pmod);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_base_gt_NOUPDATE_base',  con_base_nou);
contrasts{end+1} = tcon_entry('NOUPDATE_base_gt_UPDATE_postsearch_base', -con_base_nou);
contrasts{end+1} = tcon_entry('UPDATE_postsearch_pmod_gt_NOUPDATE_base',  con_pmod_nou);
contrasts{end+1} = tcon_entry('NOUPDATE_base_gt_UPDATE_postsearch_pmod', -con_pmod_nou);

report_contrast_cols('UPDATE_postsearch_base', updateBaseCols);
report_contrast_cols('UPDATE_postsearch_pmod', updatePmodCols);
report_contrast_cols('NOUPDATE_base',          noupdateBaseCols);
end

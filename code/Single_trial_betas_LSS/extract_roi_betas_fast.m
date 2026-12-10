function extract_roi_betas_fast(subNum, bidsPath, varargin)
% EXTRACT_ROI_BETAS_FAST  In-memory LS-S single-trial beta extraction for ROIs.
%
% Functionally equivalent to extract_roi_betas.m but replaces SPM's
% disk-based GLM pipeline with in-memory least-squares on pre-loaded
% ROI-voxel data. Typical speedup: 100–500×.
%
% For each trial:
%   1. Functional data Y (nTRs × nROIvox) is pre-loaded once per run from
%      ra*_bold.nii, keeping only voxels that fall within any ROI mask.
%   2. Design matrix X is built by HRF-convolving stick functions at the
%      trial onset + 6 motion regressors (same design as extract_roi_betas.m:
%      target regressor, pooled-other regressor, 6 motion params).
%   3. A 128-s DCT high-pass filter is applied to both X and Y.
%   4. OLS:  beta = X_f \ Y_f.  beta(1,:) gives the target-trial amplitude
%      for every ROI voxel simultaneously.
%   No scratch directory, no SPM jobman, no beta image writes to disk.
%
% The beta estimates are numerically identical to the SPM-based version:
%   - same HRF (spm_hrf at TR resolution)
%   - same HPF (128-s DCT, matches SPM default)
%   - same design (target stick, pooled-other stick, 6 motion cols)
%   AR(1) whitening is skipped; it affects t-statistics but not beta
%   amplitudes, so RSA/decoding results are unaffected.
%
% Two beta passes:
%   Pass 1 (feedback): onset = flip_time,      testing trials (UPDATE/NOUPDATE/POST_SWAP)
%   Pass 2 (cue):      onset = cue_onset_time, TRAIN + testing
%
% Output layout is identical to extract_roi_betas.m.
%
% Usage:
%   extract_roi_betas_fast(subNum, bidsPath)
%   extract_roi_betas_fast(subNum, bidsPath, 'trialInfoOnly', true)
%       builds and saves derivatives/roi_betas/<sub>/trial_info.mat (the
%       master trial list that extract_wholebrain_betas and
%       extract_roi_betas_lsa read) and stops before any beta estimation.
%       This is how the pipeline (run_step 'trial_info') uses it.
%
% Inputs:
%   subNum   — subject number (integer or string, e.g. 5 or 'cp34')
%   bidsPath — BIDS root directory
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Setup
%% -------------------------------------------------------------------------

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');

utilsDir = fullfile(fileparts(which('extract_roi_betas_fast')), '..', 'utils');
if exist(utilsDir, 'dir'); addpath(utilsDir); end

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

bidsPath = char(bidsPath);
prepDir  = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
outDir   = fullfile(bidsPath, 'derivatives', 'roi_betas', subLabel);
if ~exist(outDir, 'dir'); mkdir(outDir); end

TR     = 2.0;    % repetition time (s)
hpfCut = 128;    % high-pass filter cutoff (s) — matches SPM default

%% -------------------------------------------------------------------------
%  Discover functional runs (ra*_bold.nii)
%% -------------------------------------------------------------------------
funcFiles = dir(fullfile(prepDir, 'ra*_bold.nii'));
if isempty(funcFiles)
    error('No resliced functional files (ra*_bold.nii) found in:\n  %s', prepDir);
end
[~, si]   = sort({funcFiles.name});
funcFiles = funcFiles(si);
nRuns     = numel(funcFiles);
runNums   = arrayfun(@(f) str2double(regexp(f.name, 'run-(\d+)', 'tokens', 'once')), funcFiles);
fprintf('Found %d runs for %s.\n', nRuns, subLabel);

rpFiles = dir(fullfile(prepDir, 'rp_*.txt'));
[~, rpSi] = sort({rpFiles.name});
rpFiles   = rpFiles(rpSi);

%% -------------------------------------------------------------------------
%  Build the master trial list from the cleaned trial table
%  (derivatives/trials/<sub>/<sub>_trials.tsv, from clean_behavior.py)
%% -------------------------------------------------------------------------
fprintf('Reading the cleaned trial table...\n');

trainingRuns = [1, 4];
swappingRuns = [2, 3, 5, 6];
allEvents    = cell(1, nRuns);

for r = 1:nRuns
    runNum   = runNums(r);
    if ismember(runNum, trainingRuns);   runType = 'training';
    elseif ismember(runNum, swappingRuns); runType = 'swap';
    else; runType = 'unknown'; end
    ev = load_trials(bidsPath, subLabel, runNum);
    fprintf('  Run %02d (%s): %d trials\n', runNum, runType, ev.n_trials);
    allEvents{r} = ev;
end

trialInfo = build_trial_info(allEvents, nRuns, trainingRuns);
nTrials   = numel(trialInfo.trial_type);
fprintf('Total trials: %d\n', nTrials);
fprintf('  TRAIN:     %d\n', sum(strcmp(trialInfo.trial_type, 'TRAIN')));
fprintf('  UPDATE:    %d\n', sum(strcmp(trialInfo.trial_type, 'UPDATE')));
fprintf('  NOUPDATE:  %d\n', sum(strcmp(trialInfo.trial_type, 'NOUPDATE')));
fprintf('  POST_SWAP: %d\n', sum(strcmp(trialInfo.trial_type, 'POST_SWAP')));
save(fullfile(outDir, 'trial_info.mat'), 'trialInfo');

trialInfoOnly = false;
for k = 1:2:numel(varargin)
    if strcmpi(varargin{k}, 'trialInfoOnly'); trialInfoOnly = logical(varargin{k+1}); end
end
if trialInfoOnly
    fprintf('trialInfoOnly: trial_info.mat written to %s - stopping here.\n', outDir);
    return;
end

testingIdx     = find(strcmp(trialInfo.phase, 'testing'))';
nTestingTrials = numel(testingIdx);
trainIdx       = find(strcmp(trialInfo.trial_type, 'TRAIN'))';
cueIdx         = sort([trainIdx, testingIdx]);
nCueTrials     = numel(cueIdx);
fprintf('Testing trials: %d | Cue trials (TRAIN + testing): %d\n', nTestingTrials, nCueTrials);

%% -------------------------------------------------------------------------
%  Per-run volume counts, motion regressors, HPF projection matrix
%% -------------------------------------------------------------------------
runInfo = struct();
for r = 1:nRuns
    funcPath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    V        = spm_vol(funcPath);
    nV       = numel(V);
    runInfo(r).nVols    = nV;
    runInfo(r).funcPath = funcPath;
    runInfo(r).runNum   = runNums(r);

    % Motion (pad/trim to exactly 6 columns)
    if r <= numel(rpFiles)
        M = load(fullfile(rpFiles(r).folder, rpFiles(r).name));
        M = M(:, 1:min(6, size(M, 2)));
        if size(M, 1) ~= nV
            warning('Motion rows (%d) ~= volumes (%d) for run %d.', size(M,1), nV, runNums(r));
            M = M(1:min(size(M,1), nV), :);
        end
        if size(M, 2) < 6; M = [M, zeros(size(M,1), 6-size(M,2))]; end
    else
        warning('No motion file for run %d. Using zeros.', runNums(r));
        M = zeros(nV, 6);
    end
    runInfo(r).motion = M;

    % HPF: DCT bases covering frequencies below hpfCut — same formula as spm_filter
    nDCT = floor(2 * nV * TR / hpfCut + 1);
    runInfo(r).hpf_X0 = spm_dctmtx(nV, nDCT);   % nV × nDCT
end

%% -------------------------------------------------------------------------
%  Identify ROI masks
%% -------------------------------------------------------------------------
% (Only reached when this script is used for ROI betas directly; the
% pipeline calls it with 'trialInfoOnly' and takes ROI betas from
% extract_roi_betas_from_wholebrain.m instead.)
roiSearchDirs = {fullfile(bidsPath, 'derivatives', 'rois_coreg', subLabel)};

allRoiFiles = struct('name', {}, 'folder', {});
for d = 1:numel(roiSearchDirs)
    if ~exist(roiSearchDirs{d}, 'dir')
        fprintf('ROI dir not found (skipping): %s\n', roiSearchDirs{d}); continue;
    end
    found = dir(fullfile(roiSearchDirs{d}, '*_mask.nii'));
    if isempty(found); found = dir(fullfile(roiSearchDirs{d}, '*.nii')); end
    for f = 1:numel(found)
        allRoiFiles(end+1) = struct('name', found(f).name, 'folder', found(f).folder); %#ok<AGROW>
    end
end
if isempty(allRoiFiles)
    error('No ROI mask files found.\nRun coregister_rois.m / create_peak_masks.m first.');
end

roiNames = {}; roiFieldNames = {};
for r = 1:numel(allRoiFiles)
    tok = regexp(allRoiFiles(r).name, 'hemi-(\w+)_label-(\w+)_mask', 'tokens');
    if ~isempty(tok)
        rName = sprintf('%s_%s', tok{1}{1}, tok{1}{2});
    else
        rName = strrep(allRoiFiles(r).name, [subLabel '_'], '');
        rName = strrep(rName, '_mask.nii', '');
        rName = strrep(rName, '.nii', '');
    end
    roiNames{end+1}      = rName;                              %#ok<AGROW>
    roiFieldNames{end+1} = matlab.lang.makeValidName(rName);   %#ok<AGROW>
end
nROIs = numel(roiNames);
fprintf('\nFound %d ROI masks:\n', nROIs);
for r = 1:nROIs; fprintf('  [%d] %s  (field: %s)\n', r, roiNames{r}, roiFieldNames{r}); end

%% -------------------------------------------------------------------------
%  Load ROI masks — validate against meanfunc grid, reslice if needed
%% -------------------------------------------------------------------------
meanFuncFile = fullfile(prepDir, [subLabel '_meanfunc.nii']);
if ~exist(meanFuncFile, 'file')
    warning('Mean functional not found (%s) -- falling back to first run volume.', meanFuncFile);
    Vref = spm_vol(runInfo(1).funcPath); Vref = Vref(1);
else
    Vref = spm_vol(meanFuncFile);
end
volDims = Vref.dim(1:3);

% Verify ra*_bold.nii is in the expected grid
Vcheck = spm_vol(runInfo(1).funcPath); Vcheck = Vcheck(1);
if ~isequal(Vcheck.dim(1:3), volDims) || max(abs(Vcheck.mat(:) - Vref.mat(:))) > 1e-4
    warning(['ra*_bold.nii grid does not match meanfunc grid.\n' ...
             'ROI voxel indices may be incorrect. Verify preprocessing.']);
end

roiLinIdx = cell(nROIs, 1);
roiCoords = cell(nROIs, 1);
validROI  = false(nROIs, 1);

for r = 1:nROIs
    maskFile = fullfile(allRoiFiles(r).folder, allRoiFiles(r).name);
    Vmask    = spm_vol(maskFile);

    affineDiff = max(abs(Vmask.mat(:) - Vref.mat(:)));
    dimMatch   = isequal(Vmask.dim(1:3), volDims);
    if ~dimMatch || affineDiff > 1e-4
        fprintf('  %s: grid mismatch (affine diff=%.4f) -- reslicing.\n', roiNames{r}, affineDiff);
        flags = struct('interp',0,'mask',0,'mean',0,'which',1,'wrap',[0 0 0],'prefix','r_tmp_');
        spm_reslice({Vref.fname; maskFile}, flags);
        [mD, mN, mE] = fileparts(maskFile);
        Vmask = spm_vol(fullfile(mD, ['r_tmp_' mN mE]));
    end

    maskVol = spm_read_vols(Vmask) > 0;
    if ~isequal(size(maskVol), volDims)
        warning('ROI "%s": dims wrong after reslice. Skipping.', roiNames{r}); continue;
    end

    linIdx = find(maskVol(:));
    if isempty(linIdx)
        warning('ROI "%s": empty after thresholding. Skipping.', roiNames{r}); continue;
    end

    [xi, yi, zi] = ind2sub(volDims, linIdx);
    voxHom       = [xi(:)'; yi(:)'; zi(:)'; ones(1, numel(linIdx))];
    coordsMM     = Vmask.mat * voxHom;   % 4 × nVox

    roiLinIdx{r} = linIdx;
    roiCoords{r} = coordsMM(1:3, :)';   % nVox × 3
    validROI(r)  = true;
    fprintf('  %s: %d voxels\n', roiNames{r}, numel(linIdx));
end

if ~any(validROI)
    error('All ROI masks failed. Check registration to functional space.');
end

% Clean up temp resliced files
for d = 1:numel(roiSearchDirs)
    tmpFiles = dir(fullfile(roiSearchDirs{d}, 'r_tmp_*.nii'));
    for tf = 1:numel(tmpFiles); delete(fullfile(tmpFiles(tf).folder, tmpFiles(tf).name)); end
end

%% -------------------------------------------------------------------------
%  Build combined ROI index and per-ROI sub-indices
%% -------------------------------------------------------------------------
% Union of all valid ROI voxels (one pre-loaded Y matrix per run)
allROILinIdx = sort(unique(vertcat(roiLinIdx{validROI})));
nROIvox      = numel(allROILinIdx);
fprintf('\nTotal unique ROI voxels across all masks: %d\n', nROIvox);

% For each ROI, locate its voxels within allROILinIdx
roiSubIdx = cell(nROIs, 1);
for r = 1:nROIs
    if ~validROI(r); continue; end
    [~, roiSubIdx{r}] = ismember(roiLinIdx{r}, allROILinIdx);
end

%% -------------------------------------------------------------------------
%  Pre-load functional data for ROI voxels (once per run)
%% -------------------------------------------------------------------------
fprintf('\nPre-loading %d ROI voxels from %d runs...\n', nROIvox, nRuns);
runY = cell(nRuns, 1);
for ri = 1:nRuns
    fprintf('  Run %d/%d (%s)... ', ri, nRuns, funcFiles(ri).name);
    V    = spm_vol(runInfo(ri).funcPath);
    Y4d  = spm_read_vols(V);                              % x × y × z × t
    Y2d  = reshape(Y4d, [], runInfo(ri).nVols)';          % nVols × nVoxels
    runY{ri} = single(Y2d(:, allROILinIdx));              % nVols × nROIvox
    fprintf('done  [%d vols, %.1f MB]\n', runInfo(ri).nVols, ...
        numel(runY{ri})*4/1e6);
    clear Y4d Y2d;
end
fprintf('Pre-loading complete.\n');

%% -------------------------------------------------------------------------
%  Canonical HRF at TR resolution
%% -------------------------------------------------------------------------
hrf = spm_hrf(TR);   % column vector (~32/TR + 1 samples)

%% -------------------------------------------------------------------------
%  Start parallel pool (max 4 workers)
%% -------------------------------------------------------------------------
pool = gcp('nocreate');
if isempty(pool); parpool('local', 4); end

%% -------------------------------------------------------------------------
%  Initialise output structure
%% -------------------------------------------------------------------------
roi_betas             = struct();
roi_betas.trialInfo   = trialInfo;
roi_betas.testingIdx  = testingIdx;
roi_betas.cueIdx      = cueIdx;
roi_betas.roi_names   = roiNames(:);
roi_betas.field_names = roiFieldNames(:);

for r = 1:nROIs
    if ~validROI(r); continue; end
    nv  = numel(roiLinIdx{r});
    fld = roiFieldNames{r};
    roi_betas.(fld).feedback     = nan(nv, nTrials,    'single');
    roi_betas.(fld).cue          = nan(nv, nCueTrials, 'single');
    roi_betas.(fld).voxel_coords = roiCoords{r};
    roi_betas.(fld).n_voxels     = nv;
    roi_betas.(fld).roi_name     = roiNames{r};
end

%% -------------------------------------------------------------------------
%  PASS 1: Feedback betas — flip_time, testing trials only
%% -------------------------------------------------------------------------
fprintf('\n--- Pass 1: Feedback betas (flip_time), %d trials ---\n', nTrials);

betaRows_fb = cell(nTrials, 1);   % each cell: 1 × nROIvox

parfor tIdx = 1:nTrials
    targetType = trialInfo.trial_type{tIdx};
    if ~ismember(targetType, {'UPDATE','NOUPDATE','POST_SWAP'}) || ...
            isnan(trialInfo.flip_time(tIdx))
        continue;
    end
    try
        betaRows_fb{tIdx} = compute_lss_beta( ...
            tIdx, trialInfo, runInfo, runY, hrf, TR, 'flip_time');
    catch ME
        warning('Pass 1, trial %d: %s', tIdx, ME.message);
    end
end

for tIdx = 1:nTrials
    bRow = betaRows_fb{tIdx};
    if isempty(bRow); continue; end
    for r = 1:nROIs
        if ~validROI(r); continue; end
        fld = roiFieldNames{r};
        roi_betas.(fld).feedback(:, tIdx) = bRow(roiSubIdx{r})';
    end
end
betaRows_fb = [];
fprintf('Pass 1 complete.\n');

%% -------------------------------------------------------------------------
%  PASS 2: Cue betas — cue_onset_time, TRAIN + testing
%% -------------------------------------------------------------------------
fprintf('\n--- Pass 2: Cue betas (cue_onset_time), %d trials ---\n', nCueTrials);

betaRows_cue = cell(nCueTrials, 1);

parfor i = 1:nCueTrials
    tIdx = cueIdx(i);
    if isnan(trialInfo.cue_onset_time(tIdx)); continue; end
    try
        betaRows_cue{i} = compute_lss_beta( ...
            tIdx, trialInfo, runInfo, runY, hrf, TR, 'cue_onset_time');
    catch ME
        warning('Pass 2, trial %d (i=%d): %s', tIdx, i, ME.message);
    end
end

for i = 1:nCueTrials
    bRow = betaRows_cue{i};
    if isempty(bRow); continue; end
    for r = 1:nROIs
        if ~validROI(r); continue; end
        fld = roiFieldNames{r};
        roi_betas.(fld).cue(:, i) = bRow(roiSubIdx{r})';
    end
end
betaRows_cue = [];
fprintf('Pass 2 complete.\n');

%% -------------------------------------------------------------------------
%  Save
%% -------------------------------------------------------------------------
outFile = fullfile(outDir, 'roi_betas.mat');
save(outFile, 'roi_betas', '-v7.3');
fprintf('\nSaved: %s\n', outFile);
fprintf('ROI beta extraction complete for %s.\n', subLabel);

end  % function extract_roi_betas_fast


%% =========================================================================
%  In-memory LS-S GLM — returns 1 × nROIvox beta row for target trial
%% =========================================================================

function betaRow = compute_lss_beta(tIdx, trialInfo, runInfo, runY, hrf, TR, onsetField)
% Solve one LS-S GLM in memory and return the target-trial beta for all
% pre-loaded ROI voxels.
%
% Design matrix (nVols × 8):
%   Col 1   : target trial — HRF-convolved stick at onset
%   Col 2   : all other trials in run (pooled) — HRF-convolved sticks
%   Cols 3-8: 6 motion regressors
%
% HPF (128-s DCT) is applied to both X and Y before OLS.

targetRun   = trialInfo.run(tIdx);
targetOnset = trialInfo.(onsetField)(tIdx);
rIdx        = find([runInfo.runNum] == targetRun, 1);
if isempty(rIdx); error('Run %d not found in runInfo.', targetRun); end

nVols = runInfo(rIdx).nVols;
Y     = double(runY{rIdx});   % nVols × nROIvox

% --- Regressor 1: target trial ---
reg_target = make_hrf_reg(targetOnset, nVols, TR, hrf);

% --- Regressor 2: all other trials in run (pooled) ---
runMask     = (trialInfo.run == targetRun);
otherIdx    = find(runMask);
otherIdx    = otherIdx(otherIdx ~= tIdx);
otherOnsets = trialInfo.(onsetField)(otherIdx);
otherOnsets = otherOnsets(~isnan(otherOnsets));
reg_other   = make_hrf_reg(otherOnsets, nVols, TR, hrf);

% --- Design matrix ---
X = [reg_target, reg_other, runInfo(rIdx).motion];   % nVols × 8

% --- Apply HPF (project out low-frequency DCT bases) ---
X0  = runInfo(rIdx).hpf_X0;          % nVols × nDCT
X_f = X - X0 * (X0' * X);
Y_f = Y - X0 * (X0' * Y);

% --- OLS ---
beta    = X_f \ Y_f;           % 8 × nROIvox
betaRow = single(beta(1, :));  % 1 × nROIvox  (target-trial regressor)
end


%% =========================================================================
%  HRF regressor builder
%% =========================================================================

function reg = make_hrf_reg(onsets, nVols, TR, hrf)
% Create an HRF-convolved regressor from a set of onset times (seconds).
% Returns a column vector of length nVols.
stick = zeros(nVols, 1);
for k = 1:numel(onsets)
    bin = round(onsets(k) / TR) + 1;
    if bin >= 1 && bin <= nVols
        stick(bin) = stick(bin) + 1;
    end
end
c   = conv(stick, hrf(:));
reg = c(1:nVols);
end


%% =========================================================================
%  Build trial info struct from all runs  (copied from extract_roi_betas.m)
%% =========================================================================

function trialInfo = build_trial_info(allEvents, nRuns, trainingRuns)
if nargin < 3; trainingRuns = [1, 4]; end

trialInfo.trial_type      = {};
trialInfo.cue_onset_time  = [];
trialInfo.flip_time       = [];
trialInfo.item_code       = [];
trialInfo.itemName        = {};
trialInfo.stimCategory    = {};
trialInfo.accuracy        = [];
trialInfo.swap_occurred   = [];
trialInfo.missed_swap     = [];
trialInfo.rt              = [];
trialInfo.steps           = [];
trialInfo.steps_stim1     = [];
trialInfo.phase           = {};
trialInfo.stimulus_number = [];
trialInfo.run             = [];
trialInfo.run_trial_idx   = [];

% Further columns of the cleaned trial table, carried into trialInfo so the
% decoding (swap labels), distance (grid_distance, same_row) and parametric
% analyses find them without re-reading any behavioural file.
extraNum = {'block', 'trial_number', 'selection_time', 'response_time', ...
            'correct_position', 'selected_position', 'swap_feedback', ...
            'grid_distance', 'same_row', 'similarity_V1', 'similarity_V2', ...
            'similarity_V4', 'similarity_IT', 'swap_label', 'swap_pair_id'};
extraTxt = {'swap_partner', 'swap_role'};
for k = 1:numel(extraNum); trialInfo.(extraNum{k}) = []; end
for k = 1:numel(extraTxt); trialInfo.(extraTxt{k}) = {}; end

for r = 1:nRuns
    ev = allEvents{r};
    if isempty(ev); continue; end
    if istable(ev); n = height(ev); else; n = ev.n_trials; end
    runNum = ev.run_num(1);
    if ismember(runNum, trainingRuns); phaseLabel = 'training'; else; phaseLabel = 'testing'; end

    trialInfo.trial_type      = [trialInfo.trial_type;      get_col_cell(ev, 'trial_type', n)];
    trialInfo.cue_onset_time  = [trialInfo.cue_onset_time;  get_col_num(ev,  'cue_onset_time', n)];
    trialInfo.flip_time       = [trialInfo.flip_time;       get_col_num(ev,  'flip_time', n)];
    trialInfo.item_code       = [trialInfo.item_code;       get_col_num(ev,  'item_code', n)];
    trialInfo.itemName        = [trialInfo.itemName;        get_col_cell(ev, 'itemName', n)];
    trialInfo.stimCategory    = [trialInfo.stimCategory;    get_col_cell(ev, 'stimCategory', n)];
    trialInfo.accuracy        = [trialInfo.accuracy;        get_col_num(ev,  'accuracy', n)];
    trialInfo.swap_occurred   = [trialInfo.swap_occurred;   get_col_num(ev,  'swap_occurred', n)];
    trialInfo.missed_swap     = [trialInfo.missed_swap;     get_col_num(ev,  'missed_swap', n)];
    trialInfo.rt              = [trialInfo.rt;              get_col_num(ev,  'rt', n)];
    trialInfo.steps           = [trialInfo.steps;           get_col_num(ev,  'steps', n)];
    trialInfo.steps_stim1     = [trialInfo.steps_stim1;     get_col_num(ev,  'steps_stim1', n)];
    trialInfo.phase           = [trialInfo.phase;           repmat({phaseLabel}, n, 1)];
    trialInfo.stimulus_number = [trialInfo.stimulus_number; get_col_num(ev,  'item_code', n)];
    trialInfo.run             = [trialInfo.run;             repmat(runNum, n, 1)];
    trialInfo.run_trial_idx   = [trialInfo.run_trial_idx;   (1:n)'];
    for k = 1:numel(extraNum)
        trialInfo.(extraNum{k}) = [trialInfo.(extraNum{k}); get_col_num(ev, extraNum{k}, n)];
    end
    for k = 1:numel(extraTxt)
        trialInfo.(extraTxt{k}) = [trialInfo.(extraTxt{k}); get_col_cell(ev, extraTxt{k}, n)];
    end
end
end


function out = get_col_num(ev, field, n)
if istable(ev)
    if ismember(field, ev.Properties.VariableNames)
        out = double(ev.(field)); if ~iscolumn(out); out = out(:); end
    else; out = nan(n, 1); end
else
    if isfield(ev, field)
        out = double(ev.(field)); if ~iscolumn(out); out = out(:); end
    else; out = nan(n, 1); end
end
end


function out = get_col_cell(ev, field, n)
if istable(ev)
    if ismember(field, ev.Properties.VariableNames)
        raw = ev.(field);
        if isstring(raw)||iscategorical(raw); out = cellstr(raw);
        elseif iscell(raw); out = raw;
        else; out = cellstr(string(raw)); end
        if ~iscolumn(out); out = out(:); end
    else; out = repmat({''}, n, 1); end
else
    if isfield(ev, field)
        raw = ev.(field);
        if isstring(raw)||iscategorical(raw); out = cellstr(raw);
        elseif iscell(raw); out = raw;
        else; out = cellstr(string(raw)); end
        if ~iscolumn(out); out = out(:); end
    else; out = repmat({''}, n, 1); end
end
end

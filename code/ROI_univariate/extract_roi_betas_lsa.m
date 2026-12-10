function extract_roi_betas_lsa(subNum, bidsPath, varargin)
% EXTRACT_ROI_BETAS_LSA  LS-A condition-level ROI beta extraction.
%
% Fits one GLM per run with one HRF-convolved regressor per condition
% present in that run (LS-A / standard first-level approach). Extracts
% mean beta per condition per ROI. Appropriate for univariate ROI
% comparisons between conditions.
%
% Conditions modelled:
%   TRAIN     — training trials  (flip_time onset, training runs)
%   UPDATE    — swap trials      (flip_time onset, swapping runs)
%   NOUPDATE  — no-swap trials   (flip_time onset, swapping runs)
%   POST_SWAP — post-swap trials (flip_time onset, swapping runs)
%
% Design per run (LS-A):
%   One regressor per condition present in that run (HRF-convolved sticks)
%   + 6 motion regressors
%   + 128-s DCT high-pass filter (same as SPM default)
%
% ROIs searched in (name-value 'roiDirs', set in mega_config.m):
%   default derivatives/rois_coreg/<subLabel>/       (hippocampal subfields)
%
% Betas are averaged across runs and saved as mean ± SEM across runs.
% AR(1) whitening is not applied (same as extract_roi_betas_fast.m);
% betas are unbiased but within-run noise is not decorrelated.
%
% Inputs:
%   subNum   — subject number (integer) or label string (e.g. 'kp81')
%   bidsPath — BIDS root directory
%
% Output:
%   <bidsPath>/derivatives/roi_betas_lsa/<subLabel>/roi_betas_lsa.mat
%   Fields per ROI (e.g. roi_betas_lsa.rCA1_L):
%     .feedback_mean  [nCond × 1]    mean beta across runs (feedback)
%     .feedback_sem   [nCond × 1]    SEM across runs
%     .feedback_runs  [nCond × nRuns] per-run betas (NaN if cond absent)
%     .cond_names     {nCond × 1}    condition labels
%     .n_voxels       scalar
%
% Usage:
%   extract_roi_betas_lsa('kp81', '/data/projects/mega')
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

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

bidsPath = char(bidsPath);
prepDir  = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
outDir   = fullfile(bidsPath, 'derivatives', 'roi_betas_lsa', subLabel);
if ~exist(outDir, 'dir'); mkdir(outDir); end

trialInfoFile = fullfile(bidsPath, 'derivatives', 'roi_betas', subLabel, 'trial_info.mat');

TR     = 2.0;
hpfCut = 128;

condNames    = {'TRAIN','UPDATE','NOUPDATE','POST_SWAP'};
nConds       = numel(condNames);
trainingRuns = [1 4];

fprintf('=== extract_roi_betas_lsa: %s ===\n', subLabel);
fprintf('prepDir  : %s\n', prepDir);
fprintf('outDir   : %s\n', outDir);
fprintf('trialInfo: %s\n\n', trialInfoFile);

%% -------------------------------------------------------------------------
%  Load trial info
%% -------------------------------------------------------------------------
if ~exist(trialInfoFile, 'file')
    error('trial_info.mat not found:\n  %s\nRun extract_roi_betas_fast first.', trialInfoFile);
end
tmp       = load(trialInfoFile, 'trialInfo');
trialInfo = tmp.trialInfo;
nTrials   = numel(trialInfo.trial_type);
fprintf('Loaded trial_info: %d trials\n', nTrials);

fprintf('Condition counts:\n');
for c = 1:nConds
    fprintf('  %-10s: %d\n', condNames{c}, sum(strcmp(trialInfo.trial_type, condNames{c})));
end
fprintf('\n');

%% -------------------------------------------------------------------------
%  Discover functional runs
%% -------------------------------------------------------------------------
funcFiles = dir(fullfile(prepDir, 'ra*_bold.nii'));
if isempty(funcFiles)
    error('No ra*_bold.nii files found in:\n  %s', prepDir);
end
[~, si]   = sort({funcFiles.name});
funcFiles = funcFiles(si);
nRuns     = numel(funcFiles);
runNums   = arrayfun(@(f) str2double(regexp(f.name,'run-(\d+)','tokens','once')), funcFiles);
fprintf('Found %d runs.\n', nRuns);

rpFiles = dir(fullfile(prepDir, 'rp_*.txt'));
[~, rpSi] = sort({rpFiles.name});
rpFiles   = rpFiles(rpSi);

%% -------------------------------------------------------------------------
%  Load ROI masks
%% -------------------------------------------------------------------------
% ROI folders: name-value 'roiDirs' (cell of folders; SUB is replaced by the
% subject label). Default: the hippocampal subfields in rois_coreg/<sub>.
roiSearchDirs = {fullfile(bidsPath, 'derivatives', 'rois_coreg', 'SUB')};
for k = 1:2:numel(varargin)
    if strcmpi(varargin{k}, 'roiDirs'); roiSearchDirs = cellstr(varargin{k+1}); end
end
roiSearchDirs = strrep(roiSearchDirs, 'SUB', subLabel);

allRoiFiles = struct('name', {}, 'folder', {});
for d = 1:numel(roiSearchDirs)
    if ~exist(roiSearchDirs{d}, 'dir')
        fprintf('ROI dir not found (skipping): %s\n', roiSearchDirs{d}); continue;
    end
    found = dir(fullfile(roiSearchDirs{d}, '**', '*.nii'));
    for f = 1:numel(found)
        allRoiFiles(end+1) = struct('name', found(f).name, 'folder', found(f).folder); %#ok<AGROW>
    end
end
if isempty(allRoiFiles)
    error('No ROI mask files found. Check derivatives/rois_coreg and derivatives/masks.');
end

% Build ROI names and MATLAB-valid field names
roiNames      = {};
roiFieldNames = {};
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
fprintf('\nFound %d ROI masks.\n', nROIs);

%% -------------------------------------------------------------------------
%  Load masks — reslice to functional grid if needed
%% -------------------------------------------------------------------------
meanFuncFile = fullfile(prepDir, [subLabel '_meanfunc.nii']);
if ~exist(meanFuncFile, 'file')
    Vref = spm_vol(fullfile(funcFiles(1).folder, funcFiles(1).name));
    Vref = Vref(1);
else
    Vref = spm_vol(meanFuncFile);
end
volDims = Vref.dim(1:3);

roiLinIdx = cell(nROIs, 1);
validROI  = false(nROIs, 1);

for r = 1:nROIs
    maskFile = fullfile(allRoiFiles(r).folder, allRoiFiles(r).name);
    Vmask    = spm_vol(maskFile);

    affineDiff = max(abs(Vmask.mat(:) - Vref.mat(:)));
    dimMatch   = isequal(Vmask.dim(1:3), volDims);
    if ~dimMatch || affineDiff > 1e-4
        fprintf('  %s: reslicing to functional grid.\n', roiNames{r});
        flags = struct('interp',0,'mask',0,'mean',0,'which',1,'wrap',[0 0 0],'prefix','r_tmp_');
        spm_reslice({Vref.fname; maskFile}, flags);
        [mD, mN, mE] = fileparts(maskFile);
        Vmask = spm_vol(fullfile(mD, ['r_tmp_' mN mE]));
    end

    maskVol = spm_read_vols(Vmask) > 0;
    linIdx  = find(maskVol(:));
    if isempty(linIdx)
        warning('ROI "%s": empty after thresholding. Skipping.', roiNames{r}); continue;
    end

    roiLinIdx{r} = linIdx;
    validROI(r)  = true;
    fprintf('  %-35s  %d voxels\n', roiNames{r}, numel(linIdx));
end

% Clean up temp resliced files
for d = 1:numel(roiSearchDirs)
    tmpFiles = dir(fullfile(roiSearchDirs{d}, 'r_tmp_*.nii'));
    for tf = 1:numel(tmpFiles); delete(fullfile(tmpFiles(tf).folder, tmpFiles(tf).name)); end
end

if ~any(validROI)
    error('All ROI masks failed. Check registration.');
end

% Union voxel index for efficient loading
allROILinIdx = sort(unique(vertcat(roiLinIdx{validROI})));
nROIvox      = numel(allROILinIdx);
fprintf('\nTotal unique ROI voxels: %d\n\n', nROIvox);

% Per-ROI sub-indices into allROILinIdx
roiSubIdx = cell(nROIs, 1);
for r = 1:nROIs
    if ~validROI(r); continue; end
    [~, roiSubIdx{r}] = ismember(roiLinIdx{r}, allROILinIdx);
end

%% -------------------------------------------------------------------------
%  Canonical HRF
%% -------------------------------------------------------------------------
hrf = spm_hrf(TR);

%% -------------------------------------------------------------------------
%  Initialise output accumulators: [nConds × nRuns] per ROI
%% -------------------------------------------------------------------------
% Store per-run betas for each condition; NaN if condition absent in run
runBetas = nan(nROIs, nConds, nRuns);   % [nROIs × nConds × nRuns]

%% -------------------------------------------------------------------------
%  Main loop: one LS-A GLM per run
%% -------------------------------------------------------------------------
fprintf('--- LS-A GLM: one per run ---\n\n');

for ri = 1:nRuns
    runNum   = runNums(ri);
    funcPath = fullfile(funcFiles(ri).folder, funcFiles(ri).name);
    fprintf('Run %d/%d (run-%02d)...\n', ri, nRuns, runNum);

    % --- Load functional data for ROI voxels only ---
    % spm_get_data reads voxel coordinates directly from disk (one volume at
    % a time internally), avoiding loading the full 4D array. Peak RAM:
    % [nVols × nROIvox] instead of [nVols × nVoxTotal × 2].
    V   = spm_vol(funcPath);
    nV  = numel(V);
    [ix, iy, iz] = ind2sub(volDims, allROILinIdx);
    XYZ = [ix(:)'; iy(:)'; iz(:)'];      % 3 × nROIvox  (voxel coordinates)
    Y   = double(spm_get_data(V, XYZ));  % nVols × nROIvox

    % --- Motion regressors ---
    if ri <= numel(rpFiles)
        M = load(fullfile(rpFiles(ri).folder, rpFiles(ri).name));
        M = M(1:min(size(M,1), nV), 1:min(6, size(M,2)));
        if size(M,1) < nV; M(end+1:nV, :) = 0; end
        if size(M,2) < 6;  M(:, end+1:6)  = 0; end
    else
        warning('No motion file for run %d. Using zeros.', runNum);
        M = zeros(nV, 6);
    end

    % --- HPF: DCT bases ---
    nDCT = floor(2 * nV * TR / hpfCut + 1);
    X0   = spm_dctmtx(nV, nDCT);   % nV × nDCT

    % --- Trials in this run ---
    runMask = (trialInfo.run == runNum);

    % --- Build condition regressors (LS-A) ---
    condCols      = nan(nV, nConds);
    condsPresent  = false(nConds, 1);

    for c = 1:nConds
        condMask = runMask & strcmp(trialInfo.trial_type, condNames{c});
        onsets   = trialInfo.flip_time(condMask);
        onsets   = onsets(~isnan(onsets));

        if isempty(onsets)
            % Condition absent in this run — leave column as NaN sentinel
            condCols(:, c) = 0;   % zero column, will be excluded below
            continue;
        end

        condCols(:, c) = make_hrf_reg(onsets, nV, TR, hrf);
        condsPresent(c) = true;
    end

    if ~any(condsPresent)
        fprintf('  No valid condition onsets found — skipping run.\n');
        continue;
    end

    % --- Design matrix: present conditions + motion ---
    X = [condCols(:, condsPresent), M];   % nV × (nPresent + 6)

    % --- Apply HPF (project out low-frequency DCT bases) ---
    X_f = X - X0 * (X0' * X);
    Y_f = Y - X0 * (X0' * Y);

    % --- OLS ---
    beta = X_f \ Y_f;   % (nPresent+6) × nROIvox

    % --- Extract mean beta per ROI per condition ---
    presentIdx = find(condsPresent);
    for ci = 1:numel(presentIdx)
        c        = presentIdx(ci);
        betaRow  = beta(ci, :);   % 1 × nROIvox

        for r = 1:nROIs
            if ~validROI(r); continue; end
            vox = betaRow(roiSubIdx{r});
            vox = vox(isfinite(vox));
            if ~isempty(vox)
                runBetas(r, c, ri) = mean(vox);
            end
        end
    end

    fprintf('  Conditions modelled: %s\n', strjoin(condNames(condsPresent), ', '));
    fprintf('  Done.\n\n');
end

%% -------------------------------------------------------------------------
%  Average across runs: mean and SEM per condition per ROI
%% -------------------------------------------------------------------------
fprintf('--- Averaging across runs ---\n\n');

roi_betas_lsa = struct();
roi_betas_lsa.cond_names = condNames(:);
roi_betas_lsa.roi_names  = roiNames(:);
roi_betas_lsa.field_names = roiFieldNames(:);

fprintf('%-35s', 'ROI');
for c = 1:nConds; fprintf('  %10s', condNames{c}); end
fprintf('\n%s\n', repmat('-', 1, 35 + nConds*12));

for r = 1:nROIs
    if ~validROI(r); continue; end
    fld = roiFieldNames{r};

    fb_runs = squeeze(runBetas(r, :, :));   % [nConds × nRuns]

    fb_mean = nan(nConds, 1);
    fb_sem  = nan(nConds, 1);
    for c = 1:nConds
        vals = fb_runs(c, :);
        vals = vals(~isnan(vals));
        if numel(vals) >= 1
            fb_mean(c) = mean(vals);
            fb_sem(c)  = std(vals) / sqrt(numel(vals));
        end
    end

    roi_betas_lsa.(fld).feedback_mean = fb_mean;
    roi_betas_lsa.(fld).feedback_sem  = fb_sem;
    roi_betas_lsa.(fld).feedback_runs = fb_runs;
    roi_betas_lsa.(fld).cond_names    = condNames(:);
    roi_betas_lsa.(fld).n_voxels      = numel(roiLinIdx{r});

    fprintf('%-35s', roiNames{r});
    for c = 1:nConds; fprintf('  %10.4f', fb_mean(c)); end
    fprintf('\n');
end

%% -------------------------------------------------------------------------
%  Save
%% -------------------------------------------------------------------------
outFile = fullfile(outDir, 'roi_betas_lsa.mat');
save(outFile, 'roi_betas_lsa', '-v7.3');
fprintf('\nSaved: %s\n', outFile);
fprintf('Done — %s.\n', subLabel);

end


%% =========================================================================
%  HRF regressor builder
%% =========================================================================

function reg = make_hrf_reg(onsets, nVols, TR, hrf)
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

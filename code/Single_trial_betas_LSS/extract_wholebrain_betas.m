function extract_wholebrain_betas(subNum, bidsPath, maskFile, varargin)
% EXTRACT_WHOLEBRAIN_BETAS  LS-S single-trial beta extraction for all brain voxels.
%
% Identical algorithm to extract_roi_betas_fast.m (same HRF, same HPF, same
% design matrix) but operates on all voxels within a brain mask rather than
% predefined ROIs. Output is used by svm_searchlight_item.m.
%
% Memory strategy (adaptive voxel-split):
%
%   Before each run, available physical RAM is checked.  The brain voxels are
%   split into N_SPLITS groups such that each group's Y_run fits in RAM with
%   1.5× headroom.  The run is then loaded N_SPLITS times (once per group).
%
%   N_SPLITS = 1  →  single load, same speed as before.
%   N_SPLITS = 2  →  two loads, each half the size.  Re-reading NIfTI is cheap
%                    (sequential file access, NFS-cached after first pass);
%                    scattered disk seeks (disk-spill approach) are not.
%
%   Output betaFB/betaCue are streamed to the output matfile — never in RAM.
%   Neither the beta arrays nor Y_run ever exceed RAM at the same time.
%
%   Peak RAM per split: (nVols × nBrainVox/N_SPLITS × 4 B) + MATLAB base.
%
% Two beta types (single pass per run per split):
%   Feedback: onset = flip_time,      UPDATE/NOUPDATE/POST_SWAP trials
%   Cue:      onset = cue_onset_time, TRAIN + testing trials
%
% Output:
%   <bidsPath>/derivatives/roi_betas/<subLabel>/wholebrain_betas.mat
%
% Usage:
%   extract_wholebrain_betas(subNum, bidsPath)
%   extract_wholebrain_betas(subNum, bidsPath, '/path/to/mask.nii')
%   extract_wholebrain_betas(subNum, bidsPath, [], 'funcPrefix', 'wra')
%
% Optional name-value pairs (after maskFile):
%   'funcPrefix' : prefix of functional files to load (default: 'ra')
%                  Use 'wra' after running normalize_functionals.m
%
% Authors: Daniel Janko, 2026

%% ── Setup ────────────────────────────────────────────────────────────────────
if ~exist('spm','file'); error('SPM12 not found on MATLAB path.'); end
spm('defaults','fmri');

utilsDir = fullfile(fileparts(which('extract_wholebrain_betas')), '..', 'utils');
if exist(utilsDir,'dir'); addpath(utilsDir); end

% Parse optional name-value pairs
p = inputParser;
addParameter(p, 'funcPrefix', 'ra',   @(x) ischar(x)||isstring(x));
addParameter(p, 'overwrite',  false,  @islogical);
parse(p, varargin{:});
funcPrefix = char(p.Results.funcPrefix);
overwrite  = p.Results.overwrite;

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    s = char(subNum);
    if startsWith(s, 'sub-'); subLabel = s; else; subLabel = ['sub-' s]; end
end
bidsPath = char(bidsPath);

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
outDir  = fullfile(bidsPath, 'derivatives', 'roi_betas',     subLabel);
if ~exist(outDir,'dir'); mkdir(outDir); end

TR       = 2.0;
hpfCut   = 128;
CHUNK    = 20000;   % voxels per chunk within each split
HEADROOM = 1.5;     % require 1.5× Y_run size as free RAM before loading

fprintf('=== extract_wholebrain_betas: %s ===\n', subLabel);

%% ── Brain mask ───────────────────────────────────────────────────────────────
if nargin < 3 || isempty(maskFile)
    prepSubDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
    anatDir    = fullfile(bidsPath, 'derivatives', 'anat', subLabel);
    c1Dirs     = {prepSubDir, anatDir, ...
                  fullfile(bidsPath,'rawdata',subLabel,'anat')};
    c1File = '';
    for d = 1:numel(c1Dirs)
        hits = dir(fullfile(c1Dirs{d}, 'c1*.nii'));
        hits = hits(strncmp({hits.name}, 'c1', 2));
        if ~isempty(hits)
            c1File = fullfile(hits(1).folder, hits(1).name);
            break;
        end
    end
    candidates = {};
    if ~isempty(c1File); candidates{end+1} = c1File; end
    candidates{end+1} = fullfile(bidsPath,'derivatives','firstlevel',subLabel,'cue','mask.nii');
    candidates{end+1} = fullfile(bidsPath,'derivatives','firstlevel',subLabel,'feedback','mask.nii');
    candidates{end+1} = fullfile(bidsPath,'derivatives','firstlevel',subLabel,'mask.nii');
    maskFile = '';
    for k = 1:numel(candidates)
        if exist(candidates{k},'file'); maskFile = candidates{k}; break; end
    end
    assert(~isempty(maskFile), 'No brain mask found. Specify maskFile explicitly.');
end

%% ── Functional files + motion ────────────────────────────────────────────────
funcPattern = [funcPrefix '*_bold.nii'];
funcFiles = dir(fullfile(prepDir, funcPattern));
assert(~isempty(funcFiles), 'No %s found in %s', funcPattern, prepDir);
fprintf('Functional prefix: %s\n', funcPrefix);
[~, si] = sort({funcFiles.name});
funcFiles = funcFiles(si);
nRuns   = numel(funcFiles);

Vmask  = spm_vol(maskFile);
Ymask_ = spm_read_vols(Vmask);
if max(Ymask_(:)) <= 1 && mean(Ymask_(:) > 0) > 0.3
    Ymask = Ymask_ >= 0.2;
    fprintf('GM probability map detected — thresholding at p >= 0.2\n');
else
    Ymask = Ymask_ > 0;
end
clear Ymask_;
maskLinIdx = find(Ymask(:));
nBrainVox  = numel(maskLinIdx);
dimVol     = Vmask.dim(1:3);
affine     = Vmask.mat;
fprintf('Brain mask: %d voxels  [%s]\n', nBrainVox, maskFile);
runNums = arrayfun(@(f) str2double(regexp(f.name,'run-(\d+)','tokens','once')), funcFiles);
fprintf('Found %d runs.\n', nRuns);

rpFiles = dir(fullfile(prepDir, 'rp_*.txt'));
[~, rpSi] = sort({rpFiles.name});
rpFiles = rpFiles(rpSi);

runInfo = struct();
for r = 1:nRuns
    V  = spm_vol(fullfile(funcFiles(r).folder, funcFiles(r).name));
    nV = numel(V);
    runInfo(r).nVols    = nV;
    runInfo(r).funcPath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    runInfo(r).runNum   = runNums(r);
    if r <= numel(rpFiles)
        M = load(fullfile(rpFiles(r).folder, rpFiles(r).name));
        M = M(:, 1:min(6,size(M,2)));
        if size(M,1) ~= nV; M = M(1:min(end,nV),:); end
        if size(M,2) < 6;   M = [M, zeros(size(M,1), 6-size(M,2))]; end
    else
        M = zeros(nV, 6);
    end
    runInfo(r).motion = M;
    nDCT = floor(2 * nV * TR / hpfCut + 1);
    runInfo(r).hpf_X0 = spm_dctmtx(nV, nDCT);
end

%% ── Trial info ───────────────────────────────────────────────────────────────
infoFile = fullfile(outDir, 'trial_info.mat');
assert(exist(infoFile,'file')==2, 'trial_info.mat not found: %s', infoFile);
T = load(infoFile);
if isfield(T,'trialInfo'); trialInfo = T.trialInfo; else; trialInfo = T; end
nTrials = numel(trialInfo.trial_type);

fprintf('Total trials: %d\n', nTrials);

%% ── Pre-create output matfile (no RAM allocation) ────────────────────────────
% Both betaFB and betaCue span all nTrials columns.
% betaFB column i = beta using flip_time       for trial i (0 if flip_time NaN).
% betaCue column i = beta using cue_onset_time for trial i (0 if onset NaN).
outFile = fullfile(outDir, 'wholebrain_betas.mat');
if overwrite && exist(outFile, 'file')
    delete(outFile);
    fprintf('Deleted existing wholebrain_betas.mat (overwrite=true).\n');
end
fprintf('\nInitialising output file on disk...\n');
mf = matfile(outFile, 'Writable', true);
mf.betaFB( nBrainVox, nTrials) = single(0);
mf.betaCue(nBrainVox, nTrials) = single(0);
fprintf('Output file ready: %s\n', outFile);

%% ── HRF ──────────────────────────────────────────────────────────────────────
hrf = spm_hrf(TR);
warning('off', 'MATLAB:rankDeficientMatrix');

%% ── Main extraction pass ─────────────────────────────────────────────────────
fprintf('\n--- Main extraction pass (%d runs) ---\n', nRuns);

for r = 1:nRuns
    runNum = runInfo(r).runNum;
    nV     = runInfo(r).nVols;

    fbInRun  = find(trialInfo.run(:) == runNum & ~isnan(trialInfo.flip_time(:)));
    cueInRun = find(trialInfo.run(:) == runNum & ~isnan(trialInfo.cue_onset_time(:)));

    if isempty(fbInRun) && isempty(cueInRun)
        fprintf('  Run %02d: no trials, skipping.\n', runNum);
        continue;
    end

    % ── Choose number of voxel splits based on available RAM ─────────────────
    % Each split loads (nVols × splitSize × 4 B) of Y_run into RAM.
    % N_SPLITS = 1  → single load (normal subjects, fast).
    % N_SPLITS > 1  → re-read NIfTI N_SPLITS times; cheaper than disk-spill
    %                 because NIfTI reads are sequential (NFS-cached after pass 1).
    Y_full_bytes = double(int64(nV) * int64(nBrainVox) * 4);
    N_SPLITS     = compute_splits(Y_full_bytes, HEADROOM);
    splitSize    = ceil(nBrainVox / N_SPLITS);

    if N_SPLITS > 1
        fprintf('  Run %02d: %d voxel splits (%.0f MB/split) — %d fb / %d cue\n', ...
            runNum, N_SPLITS, Y_full_bytes/N_SPLITS/1e6, numel(fbInRun), numel(cueInRun));
    else
        fprintf('  Run %02d: single load (%.0f MB) — %d fb / %d cue\n', ...
            runNum, Y_full_bytes/1e6, numel(fbInRun), numel(cueInRun));
    end

    % ── Precompute HPF-filtered design matrices (same for all splits) ─────────
    X0s = single(runInfo(r).hpf_X0);
    XfsFB = cell(numel(fbInRun), 1);
    for j = 1:numel(fbInRun)
        XfsFB{j} = precompute_design(fbInRun(j), trialInfo, runInfo(r), hrf, TR, 'flip_time', 'cue_onset_time');
    end
    XfsCue = cell(numel(cueInRun), 1);
    for j = 1:numel(cueInRun)
        XfsCue{j} = precompute_design(cueInRun(j), trialInfo, runInfo(r), hrf, TR, 'cue_onset_time', 'flip_time');
    end

    % ── Voxel-split loop ──────────────────────────────────────────────────────
    Vspm = spm_vol(runInfo(r).funcPath);

    for sp = 1:N_SPLITS
        spGlobal = ((sp-1)*splitSize + 1) : min(sp*splitSize, nBrainVox);
        spLinIdx = maskLinIdx(spGlobal);   % NIfTI linear indices for this split
        nSpVox   = numel(spGlobal);

        % Load this split volume-by-volume.
        % Peak RAM: nVols × nSpVox × 4 B (≤ Y_full_bytes/N_SPLITS).
        % spm_read_vols on one 3D frame returns double (~7 MB); freed each iter.
        Y_split = zeros(nV, nSpVox, 'single');
        for t = 1:nV
            vol = spm_read_vols(Vspm(t));
            Y_split(t,:) = single(vol(spLinIdx));
        end
        Y_split(isnan(Y_split)) = 0;   % NaN from normalisation extrapolation → 0

        % ── Chunk loop within this split ─────────────────────────────────────
        nChunks = ceil(nSpVox / CHUNK);
        for ch = 1:nChunks
            localIdx = ((ch-1)*CHUNK + 1) : min(ch*CHUNK, nSpVox);
            vIdx     = spGlobal(localIdx);   % global voxel indices (for matfile writes)
            CHUNK_c  = numel(localIdx);

            Yc = Y_split(:, localIdx);
            Yc = Yc - X0s * (X0s' * Yc);   % HPF

            if ~isempty(fbInRun)
                bufFB = zeros(CHUNK_c, numel(fbInRun), 'single');
                for j = 1:numel(fbInRun)
                    if isempty(XfsFB{j}); continue; end
                    beta = XfsFB{j} \ Yc;
                    bufFB(:,j) = single(beta(1,:))';
                end
                mf.betaFB(vIdx, fbInRun) = bufFB;
                clear bufFB;
            end

            if ~isempty(cueInRun)
                bufCue = zeros(CHUNK_c, numel(cueInRun), 'single');
                for j = 1:numel(cueInRun)
                    if isempty(XfsCue{j}); continue; end
                    beta = XfsCue{j} \ Yc;
                    bufCue(:,j) = single(beta(1,:))';
                end
                mf.betaCue(vIdx, cueInRun) = bufCue;
                clear bufCue;
            end
            clear Yc;
        end
        clear Y_split;
    end

    clear X0s XfsFB XfsCue;
    fprintf('    Run %02d complete.\n', runNum);
end

warning('on', 'MATLAB:rankDeficientMatrix');

%% ── Copy TRAIN betaCue → betaFB ──────────────────────────────────────────────
% For TRAIN trials flip_time == cue_onset_time, so their feedback beta is
%% ── Save remaining metadata ──────────────────────────────────────────────────
mf.maskLinIdx = maskLinIdx;
mf.dimVol     = dimVol;
mf.affine     = affine;
mf.maskFile   = maskFile;
mf.trialInfo  = trialInfo;

fprintf('\nSaved: %s\n', outFile);
fprintf('  betaFB:  [%d vox × %d trials]  (%.0f MB)\n', ...
    nBrainVox, nTrials, nBrainVox * nTrials * 4 / 1e6);
fprintf('  betaCue: [%d vox × %d trials]  (%.0f MB)\n', ...
    nBrainVox, nTrials, nBrainVox * nTrials * 4 / 1e6);
fprintf('Done.\n');

end

%% ── Helpers ──────────────────────────────────────────────────────────────────

function N = compute_splits(Y_full_bytes, headroom)
% Returns the number of voxel splits needed so each split fits in RAM.
% Falls back to N=2 if memory() is unavailable.
try
    [~, sys] = memory();
    avail = sys.PhysicalMemory.Available;
    N = ceil(Y_full_bytes * headroom / avail);
catch
    N = 2;
end
N = max(1, N);
end

function Xf = precompute_design(tIdx, trialInfo, ri, hrf, TR, onsetField, nuisanceField)
targetOnset = trialInfo.(onsetField)(tIdx);
if isnan(targetOnset); Xf = []; return; end
nVols = ri.nVols;
reg_target  = make_hrf_reg(targetOnset, nVols, TR, hrf);
runMask     = (trialInfo.run == ri.runNum);
otherIdx    = find(runMask & (1:numel(trialInfo.run))' ~= tIdx);
otherOnsets = trialInfo.(onsetField)(otherIdx);
otherOnsets = otherOnsets(~isnan(otherOnsets));
reg_other   = make_hrf_reg(otherOnsets, nVols, TR, hrf);

% Nuisance: other-type events in this run (cue GLM gets feedback onsets;
% feedback GLM gets cue onsets).
% Trial i's OWN nuisance event is kept as a SEPARATE regressor so its
% variance is fully removed from the target beta. All other nuisance events
% are bundled into one regressor.
if nargin >= 7 && ~isempty(nuisanceField)
    allNuisOnsets = trialInfo.(nuisanceField)(runMask);   % all events in run
    ownNuis       = trialInfo.(nuisanceField)(tIdx);      % trial i's own

    % Other nuisance onsets (exclude trial i's own)
    runIdx        = find(runMask);
    ownPosInRun   = find(runIdx == tIdx, 1);
    otherNuis     = allNuisOnsets;
    if ~isempty(ownPosInRun); otherNuis(ownPosInRun) = NaN; end
    otherNuis     = otherNuis(~isnan(otherNuis));

    cols = {reg_target, reg_other};
    % Only add own-nuisance regressor if its onset differs from the target
    % onset (> 0.5 TR tolerance).  When flip_time == cue_onset_time (training
    % trials), this regressor is identical to reg_target and makes the design
    % matrix rank-deficient, driving the target beta to zero.
    if ~isnan(ownNuis) && abs(ownNuis - targetOnset) > 0.5 * TR
        cols{end+1} = make_hrf_reg(ownNuis, nVols, TR, hrf);   % own fb/cue
    end
    % Same logic for other-trials nuisance: skip if onsets are identical to
    % the other-events regressor already in cols (avoids duplicate columns).
    if ~isempty(otherNuis) && ~isequal(sort(otherNuis), sort(otherOnsets))
        cols{end+1} = make_hrf_reg(otherNuis, nVols, TR, hrf); % other fb/cue
    end
    X = single([cols{:}, ri.motion]);
else
    X = single([reg_target, reg_other, ri.motion]);
end

X0s = single(ri.hpf_X0);
Xf  = X - X0s * (X0s' * X);
end

function reg = make_hrf_reg(onsets, nVols, TR, hrf)
stick = zeros(nVols, 1);
for k = 1:numel(onsets)
    bin = round(onsets(k)/TR) + 1;
    if bin >= 1 && bin <= nVols; stick(bin) = stick(bin) + 1; end
end
c   = conv(stick, hrf(:));
reg = c(1:nVols);
end

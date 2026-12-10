function write_trial_betas_nii(subNum, bidsPath, varargin)
% WRITE_TRIAL_BETAS_NII  Export per-trial LS-S beta images as NIfTI files.
%
% Reads wholebrain_betas.mat (from extract_wholebrain_betas.m) and writes
% one 3-D NIfTI image per trial for both betaFB and betaCue arrays. Both
% arrays span all nTrials columns (column i = trial i).
%
% Also writes a binary brain mask NIfTI (brain_mask_binary.nii) derived from
% maskLinIdx, so that TDT receives a clean 0/1 mask rather than a GM
% probability map.
%
% Run once per subject. Existing images are skipped unless 'overwrite' is true.
%
% Usage:
%   write_trial_betas_nii(subNum, bidsPath)
%   write_trial_betas_nii(subNum, bidsPath, 'overwrite', true)
%
% Inputs:
%   subNum   — subject number (integer) or label string ('sub-br02', 'br02')
%   bidsPath — BIDS root directory
%
% Optional name-value pairs:
%   'overwrite' : rewrite existing images  (default: false)
%   'chunkSize' : trials per matfile read  (default: 50)
%   'verbose'   : print progress           (default: true)
%
% Outputs (bidsPath/derivatives/trial_betas/<subLabel>/):
%   fb/trial_<NNNNN>.nii      — one NIfTI per trial (betaFB, trial index)
%   cue/trial_<NNNNN>.nii     — one NIfTI per trial (betaCue, trial index)
%   brain_mask_binary.nii     — binary (0/1) brain mask for TDT
%   trial_metadata.mat        — image paths + trialInfo for use by TDT scripts
%
% Daniel Janko, 2026

%% ── Input handling ───────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'subNum');
addRequired(p,  'bidsPath',   @(x) ischar(x)||isstring(x));
addParameter(p, 'overwrite',  false, @islogical);
addParameter(p, 'chunkSize',  50,    @(x) isnumeric(x) && isscalar(x) && x >= 1);
addParameter(p, 'verbose',    true,  @islogical);
parse(p, subNum, bidsPath, varargin{:});
opt = p.Results;

spm('defaults','fmri');
bidsPath = char(opt.bidsPath);

%% ── Subject label ────────────────────────────────────────────────────────────
if isnumeric(opt.subNum)
    subLabel = sprintf('sub-%02d', opt.subNum);
else
    s = char(opt.subNum);
    if startsWith(s,'sub-'); subLabel = s; else; subLabel = ['sub-' s]; end
end

roiBetaDir = fullfile(bidsPath, 'derivatives', 'roi_betas',   subLabel);
outDir     = fullfile(bidsPath, 'derivatives', 'trial_betas', subLabel);
fbDir      = fullfile(outDir, 'fb');
cueDir     = fullfile(outDir, 'cue');
for d = {fbDir, cueDir}
    if ~exist(d{1},'dir'); mkdir(d{1}); end
end

metaFile = fullfile(outDir, 'trial_metadata.mat');
if exist(metaFile,'file') && ~opt.overwrite
    if opt.verbose
        fprintf('trial_metadata.mat already exists — skipping.\n');
        fprintf('Use write_trial_betas_nii(..., ''overwrite'', true) to regenerate.\n');
    end
    return
end

fprintf('=== write_trial_betas_nii: %s ===\n', subLabel);

%% ── Extract betas if not already done ───────────────────────────────────────
betaFile = fullfile(roiBetaDir, 'wholebrain_betas.mat');
if opt.overwrite && exist(betaFile,'file')
    delete(betaFile);
    fprintf('Deleted stale wholebrain_betas.mat.\n');
end
if ~exist(betaFile,'file')
    fprintf('wholebrain_betas.mat not found — running extract_wholebrain_betas...\n');
    extract_wholebrain_betas(subNum, bidsPath);
end
assert(exist(betaFile,'file')==2, ...
    'extract_wholebrain_betas failed to produce %s', betaFile);

%% ── Load metadata from matfile (no betas in RAM yet) ────────────────────────

B          = matfile(betaFile);
trialInfo  = B.trialInfo;
maskLinIdx = B.maskLinIdx;
nBrainVox  = numel(maskLinIdx);
dimVol     = B.dimVol;
affine     = B.affine;
srcMask    = B.maskFile;   % original c1 or functional mask (may be prob. map)
nTrials    = numel(trialInfo.trial_type);

fprintf('Brain mask: %d voxels | Trials: %d\n', nBrainVox, nTrials);

%% ── Write binary mask NIfTI ──────────────────────────────────────────────────
% maskLinIdx defines the exact voxels used in extraction. Write a clean 0/1
% NIfTI from this index so TDT never receives a probability map.
binMaskFile = fullfile(outDir, 'brain_mask_binary.nii');
if ~exist(binMaskFile,'file') || opt.overwrite
    Vref_src = spm_vol(srcMask);
    Vbin         = Vref_src;
    Vbin.fname   = binMaskFile;
    Vbin.dt      = [spm_type('uint8') 0];
    Vbin.pinfo   = [1; 0; 352];
    Vbin.descrip = sprintf('%s binary brain mask', subLabel);
    binVol = zeros(dimVol, 'uint8');
    binVol(maskLinIdx) = 1;
    spm_write_vol(Vbin, double(binVol));
    fprintf('Binary mask written: %s\n', binMaskFile);
end
maskFile = binMaskFile;   % this is what TDT scripts will use

%% ── NIfTI header template for beta images ────────────────────────────────────
Vref         = spm_vol(srcMask);
Vref.dt      = [spm_type('float32') 0];
Vref.pinfo   = [1; 0; 352];

%% ── Write feedback betas ─────────────────────────────────────────────────────
fprintf('Writing feedback beta images (%d trials)...\n', nTrials);
fbPaths  = cell(nTrials, 1);
CS       = opt.chunkSize;
nWritten = 0;
tWrite   = tic;

for cStart = 1:CS:nTrials
    cEnd  = min(cStart + CS - 1, nTrials);
    batch = B.betaFB(1:nBrainVox, cStart:cEnd);   % [nVox × CS], sequential HDF5 read

    for t = cStart:cEnd
        fname = fullfile(fbDir, sprintf('trial_%05d.nii', t));
        fbPaths{t} = fname;
        if exist(fname,'file') && ~opt.overwrite; continue; end

        vol = zeros(dimVol, 'single');
        vol(maskLinIdx) = batch(:, t - cStart + 1);

        Vo         = Vref;
        Vo.fname   = fname;
        Vo.descrip = sprintf('%s fb t%d', subLabel, t);
        spm_write_vol(Vo, vol);
        nWritten = nWritten + 1;
    end

    if opt.verbose && mod(cEnd, 200) == 0
        fprintf('  FB: %d/%d  (%.0fs)\n', cEnd, nTrials, toc(tWrite));
    end
end
fprintf('FB done: wrote %d images (%.0fs).\n', nWritten, toc(tWrite));

%% ── Write cue betas ──────────────────────────────────────────────────────────
fprintf('Writing cue beta images (%d trials)...\n', nTrials);
cuePaths = cell(nTrials, 1);
nWritten = 0;
tWrite   = tic;

for cStart = 1:CS:nTrials
    cEnd  = min(cStart + CS - 1, nTrials);
    batch = B.betaCue(1:nBrainVox, cStart:cEnd);

    for t = cStart:cEnd
        fname = fullfile(cueDir, sprintf('trial_%05d.nii', t));
        cuePaths{t} = fname;
        if exist(fname,'file') && ~opt.overwrite; continue; end

        vol = zeros(dimVol, 'single');
        vol(maskLinIdx) = batch(:, t - cStart + 1);

        Vo         = Vref;
        Vo.fname   = fname;
        Vo.descrip = sprintf('%s cue t%d', subLabel, t);
        spm_write_vol(Vo, vol);
        nWritten = nWritten + 1;
    end

    if opt.verbose && mod(cEnd, 200) == 0
        fprintf('  Cue: %d/%d  (%.0fs)\n', cEnd, nTrials, toc(tWrite));
    end
end
fprintf('Cue done: wrote %d images (%.0fs).\n', nWritten, toc(tWrite));

%% ── Save metadata ────────────────────────────────────────────────────────────
save(metaFile, 'fbPaths', 'cuePaths', 'trialInfo', ...
     'subLabel', 'maskFile', 'dimVol', 'nBrainVox');
fprintf('Saved: %s\n', metaFile);
end

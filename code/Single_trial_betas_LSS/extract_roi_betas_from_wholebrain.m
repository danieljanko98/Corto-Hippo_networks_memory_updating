function extract_roi_betas_from_wholebrain(bidsPath, varargin)
% EXTRACT_ROI_BETAS_FROM_WHOLEBRAIN
%   Extracts per-ROI single-trial betas from wholebrain_betas.mat using
%   native-space ROI masks.  For each ROI, all voxels within the brain mask
%   are averaged per trial.
%
% ── Prerequisites ────────────────────────────────────────────────────────────
%   1. Run extract_wholebrain_betas.m  →  derivatives/roi_betas/<sub>/wholebrain_betas.mat
%   2. Native-space masks already on disk at:
%        derivatives/masks/<sub>/<maskSubdir>/
%      Default maskSubdir: 'clusters'
%
% ── Important ────────────────────────────────────────────────────────────────
%   Masks must be in the SAME voxel space as the functionals used in
%   extract_wholebrain_betas (native/meanfunc space).
%   If grids differ (dim or affine mismatch), the mask is auto-resliced to the
%   wholebrain grid using nearest-neighbour interpolation.
%
% ── Beta types ───────────────────────────────────────────────────────────────
%   betaFB  : feedback-locked LS-S betas  (UPDATE / NOUPDATE / POST_SWAP)
%             column i is 0 when trial i has no flip_time (e.g. TRAIN)
%   betaCue : cue-locked LS-S betas       (all trials)
%   For TRAIN trials flip_time == cue_onset_time, so betaFB(TRAIN) == betaCue(TRAIN).
%   Use trialInfo.trial_type to select the appropriate beta per condition.
%
% Usage:
%   extract_roi_betas_from_wholebrain('/data/projects/mega')
%   extract_roi_betas_from_wholebrain('/data/projects/mega', ...
%       'maskSubdir',  'clusters',          ...   % subdir under native/<sub>/
%       'maskPattern', '*_native.nii',       ...
%       'betaType',    'both',               ...   % 'fb' | 'cue' | 'both'
%       'subjects',    {'sub-yl00','sub-bz79'})
%
% Optional name-value pairs:
%   'maskDir'       — shared directory containing masks (same for all subjects).
%                     Overrides 'maskSubdir'.  Default: per-subject native masks.
%   'maskSubdir'    — subfolder under derivatives/masks/native/<sub>/     ['clusters']
%   'maskPattern'   — glob for masks in maskDir / maskSubdir            ['*.nii']
%   'betaFile'      — wholebrain betas filename       ['wholebrain_betas.mat']
%   'outFile'       — output filename                 ['roi_singletrial_betas.mat']
%   'betaDir'       — root containing per-subject beta dirs
%                     Default: derivatives/roi_betas/
%   'betaType'      — which locked betas to extract   ['both']
%   'minVoxels'     — minimum voxels in brain mask ∩ ROI to keep ROI  [1]
%   'subjects'      — numeric array or cell of subject IDs; default: all
%   'overwrite'     — overwrite existing output files  [false]
%
% Output  (one file per subject, saved in betaDir/<sub>/):
%   result.roiNames    {nROIs × 1}          ROI label (mask filename, stripped)
%   result.n_voxels    [nROIs × 1]          voxels in mask ∩ brain mask
%   result.betaFB      [nROIs × nTrials]    single-trial feedback betas
%   result.betaCue     [nROIs × nTrials]    single-trial cue-locked betas
%   result.trialInfo                        trial metadata from wholebrain_betas
%   result.dimVol, result.affine            volume geometry
%
% Authors: Daniel Janko
% Date: 2026

%% ── Inputs ───────────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'bidsPath',    @(x) ischar(x)||isstring(x));
addParameter(p, 'maskDir',     '',                          @(x) ischar(x)||isstring(x));
addParameter(p, 'maskSubdir',  'clusters',                  @(x) ischar(x)||isstring(x));
addParameter(p, 'maskPattern', '*.nii',                     @(x) ischar(x)||isstring(x));
addParameter(p, 'betaFile',    'wholebrain_betas.mat',      @(x) ischar(x)||isstring(x));
addParameter(p, 'outFile',     'roi_singletrial_betas.mat', @(x) ischar(x)||isstring(x));
addParameter(p, 'betaDir',     '',                          @(x) ischar(x)||isstring(x));
addParameter(p, 'betaType',    'both',                      @(x) ischar(x)||isstring(x));
addParameter(p, 'minVoxels',   1,                           @isnumeric);
addParameter(p, 'subjects',    {},                          @(x) isnumeric(x)||iscell(x));
addParameter(p, 'overwrite',   false,                       @islogical);
parse(p, bidsPath, varargin{:});
opts = p.Results;

bidsPath = char(opts.bidsPath);

%% ── SPM init ─────────────────────────────────────────────────────────────────
if ~exist('spm', 'file'); error('SPM12 not found on MATLAB path.'); end
spm('defaults', 'fmri');

%% ── Resolve betaDir ──────────────────────────────────────────────────────────
if isempty(opts.betaDir)
    opts.betaDir = fullfile(bidsPath, 'derivatives', 'roi_betas');
end

doFB  = ismember(opts.betaType, {'fb',  'both'});
doCue = ismember(opts.betaType, {'cue', 'both'});

%% ── Find subjects ────────────────────────────────────────────────────────────
if isempty(opts.subjects)
    subDirs  = dir(fullfile(opts.betaDir, 'sub-*'));
    subDirs  = subDirs([subDirs.isdir]);
    subjects = {subDirs.name};
else
    if isnumeric(opts.subjects)
        subjects = arrayfun(@(n) sprintf('sub-%02d', n), opts.subjects(:)', ...
            'UniformOutput', false);
    else
        subjects = cellstr(opts.subjects);
        for k = 1:numel(subjects)
            if ~startsWith(subjects{k}, 'sub-')
                subjects{k} = ['sub-' subjects{k}];
            end
        end
    end
end

% Keep only subjects that have a wholebrain_betas.mat
hasFile = cellfun(@(s) exist(fullfile(opts.betaDir, s, opts.betaFile), 'file') == 2, subjects);
if any(~hasFile)
    warning('Missing %s for: %s', opts.betaFile, strjoin(subjects(~hasFile), ', '));
end
subjects = subjects(hasFile);
nSubs    = numel(subjects);

fprintf('=== extract_roi_betas_from_wholebrain ===\n');
fprintf('Beta dir   : %s\n', opts.betaDir);
fprintf('Beta type  : %s\n', opts.betaType);
fprintf('Subjects   : %d\n\n', nSubs);

if nSubs == 0
    error('No subjects with %s found in %s.', opts.betaFile, opts.betaDir);
end

%% ── Subject loop ─────────────────────────────────────────────────────────────
for s = 1:nSubs
    subLabel = subjects{s};
    fprintf('=== %s ===\n', subLabel);

    outPath = fullfile(opts.betaDir, subLabel, opts.outFile);
    if ~opts.overwrite && exist(outPath, 'file')
        fprintf('  Output exists — skipping (set overwrite=true to rerun).\n\n');
        continue;
    end

    %% ── Load wholebrain betas into memory ────────────────────────────────────
    betaPath = fullfile(opts.betaDir, subLabel, opts.betaFile);
    fprintf('  Loading %s ...\n', opts.betaFile);

    varsToLoad = {'maskLinIdx', 'dimVol', 'affine', 'trialInfo'};
    if doFB;  varsToLoad{end+1} = 'betaFB';  end
    if doCue; varsToLoad{end+1} = 'betaCue'; end

    tmp       = load(betaPath, varsToLoad{:});
    maskLinIdx = tmp.maskLinIdx;
    dimVol     = tmp.dimVol;
    affineVol  = tmp.affine;
    trialInfo  = tmp.trialInfo;
    nTrials    = numel(trialInfo.trial_type);
    nBrainVox  = numel(maskLinIdx);

    if doFB;  betaFB_full  = tmp.betaFB;  end
    if doCue; betaCue_full = tmp.betaCue; end
    clear tmp;

    fprintf('  Brain mask : %d voxels,  Trials : %d\n', nBrainVox, nTrials);

    % Build a fast lookup: volume linear index → row in betaFB/betaCue
    % linIdx2row(maskLinIdx(i)) = i  (0 means the voxel is outside the brain mask)
    maxLinIdx  = prod(dimVol);
    linIdx2row = zeros(maxLinIdx, 1, 'uint32');
    linIdx2row(maskLinIdx) = uint32(1:nBrainVox);

    % Reference volume struct for grid comparison / reslicing
    Vref.dim = dimVol;
    Vref.mat = affineVol;

    %% ── Find masks for this subject ──────────────────────────────────────────
    if ~isempty(opts.maskDir)
        % SUB anywhere in the path is replaced by the subject label, so one
        % template can point at per-subject folders outside
        % masks/native/<sub>/ - rois_coreg/<sub>/, for instance.
        maskSearch = strrep(char(opts.maskDir), 'SUB', subLabel);
    else
        maskSearch = fullfile(bidsPath, 'derivatives', 'masks', 'native', subLabel, opts.maskSubdir);
    end

    maskFiles = dir(fullfile(maskSearch, opts.maskPattern));
    maskFiles = maskFiles(~[maskFiles.isdir]);

    if isempty(maskFiles)
        warning('  No masks found in %s — skipping subject.\n', maskSearch);
        fprintf('\n');
        continue;
    end
    fprintf('  Masks found : %d  (%s)\n', numel(maskFiles), maskSearch);

    nROIs = numel(maskFiles);

    %% ── Initialise output arrays ─────────────────────────────────────────────
    roiNames    = cell(nROIs, 1);
    n_voxels    = zeros(nROIs, 1, 'uint32');
    betaFB_out  = nan(nROIs, nTrials, 'single');
    betaCue_out = nan(nROIs, nTrials, 'single');

    %% ── ROI extraction loop ──────────────────────────────────────────────────
    for r = 1:nROIs
        maskPath = fullfile(maskFiles(r).folder, maskFiles(r).name);
        [~, mBase, ~] = fileparts(maskFiles(r).name);

        % Clean name: strip _native suffix if present
        roiName    = regexprep(mBase, '_native$', '');
        roiNames{r} = roiName;

        %% Load mask NIfTI
        Vmask = spm_vol(maskPath);
        Ymask = spm_read_vols(Vmask);

        %% Check if grids match; reslice if not
        gridMatch = isequal(Vmask.dim(1:3), dimVol(:)') && ...
                    max(abs(Vmask.mat(:) - affineVol(:))) < 1e-3;

        if ~gridMatch
            fprintf('    [%-32s]  grid mismatch — reslicing to wholebrain space\n', roiName);
            Ymask = reslice_nn(Vmask, Ymask, Vref);
        end

        %% Map ROI voxels to brain mask rows
        roi_linIdx   = find(Ymask > 0);        % linear indices of ROI voxels
        rows_raw     = linIdx2row(roi_linIdx);  % row in betaFB (0 = outside brain mask)
        rows         = double(rows_raw(rows_raw > 0));

        nVoxMask     = numel(roi_linIdx);
        nVoxBrain    = numel(rows);
        n_voxels(r)  = nVoxBrain;

        if nVoxBrain < opts.minVoxels
            fprintf('    [%-32s]  %4d/%4d vox in brain mask — SKIPPED\n', ...
                roiName, nVoxBrain, nVoxMask);
            continue;
        end

        fprintf('    [%-32s]  %4d/%4d vox in brain mask\n', ...
            roiName, nVoxBrain, nVoxMask);

        %% Extract and average over voxels
        if doFB
            betaFB_out(r, :) = mean(betaFB_full(rows, :), 1);
        end
        if doCue
            betaCue_out(r, :) = mean(betaCue_full(rows, :), 1);
        end
    end

    %% ── Free large arrays before next subject ────────────────────────────────
    if doFB;  clear betaFB_full;  end
    if doCue; clear betaCue_full; end

    %% ── Remove ROIs that had no voxels in brain mask ─────────────────────────
    keep = n_voxels >= opts.minVoxels;
    if ~all(keep)
        fprintf('  Removing %d ROI(s) with < %d voxel(s) in brain mask.\n', ...
            sum(~keep), opts.minVoxels);
    end
    roiNames    = roiNames(keep);
    n_voxels    = n_voxels(keep);
    betaFB_out  = betaFB_out(keep, :);
    betaCue_out = betaCue_out(keep, :);

    %% ── Save ─────────────────────────────────────────────────────────────────
    result.roiNames  = roiNames;
    result.n_voxels  = double(n_voxels);
    result.trialInfo = trialInfo;
    result.dimVol    = dimVol;
    result.affine    = affineVol;
    if doFB;  result.betaFB  = betaFB_out;  end
    if doCue; result.betaCue = betaCue_out; end

    save(outPath, 'result', '-v7.3');

    fprintf('  Saved  : %s\n', outPath);
    fprintf('  ROIs   : %d kept / %d total\n\n', sum(keep), nROIs);
end

fprintf('Done.\n');
end


%% ── Helper: nearest-neighbour reslice to reference grid ─────────────────────
function Yout = reslice_nn(Vmask, Ymask, Vref)
% Samples Ymask at the voxel centres of Vref using nearest-neighbour lookup.
% Vref.dim [1×3], Vref.mat [4×4] (affine).

[X, Y, Z] = ndgrid(1:Vref.dim(1), 1:Vref.dim(2), 1:Vref.dim(3));
nVox = numel(X);

% Reference voxel coords → world → mask voxel coords
world        = Vref.mat * [X(:)'; Y(:)'; Z(:)'; ones(1, nVox, 'double')];
coords_mask  = Vmask.mat \ world;

xi = round(coords_mask(1, :));
yi = round(coords_mask(2, :));
zi = round(coords_mask(3, :));

in = xi >= 1 & xi <= Vmask.dim(1) & ...
     yi >= 1 & yi <= Vmask.dim(2) & ...
     zi >= 1 & zi <= Vmask.dim(3);

Yout = zeros(Vref.dim, 'like', Ymask);
if any(in)
    src_lin     = sub2ind(size(Ymask), xi(in), yi(in), zi(in));
    Yout(in)    = Ymask(src_lin);
end
end

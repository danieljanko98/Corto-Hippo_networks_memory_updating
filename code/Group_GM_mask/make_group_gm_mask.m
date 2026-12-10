function maskPath = make_group_gm_mask(bidsPath, threshold, voxSize)
% MAKE_GROUP_GM_MASK  Normalise individual c1 maps to MNI, average across
%                     subjects, and threshold to produce a group GM mask.
%
% Subject list is read automatically from participants.tsv.
%
% Steps:
%   1. For each subject: warp c1*.nii → MNI using y_*.nii (normalise write)
%   2. Average all normalised GM probability maps
%   3. Threshold at `threshold` to produce a binary mask
%
% Output written to:
%   <bidsPath>/derivatives/secondlevel/masks/group_gm_mask_thr<XX>.nii
%
% Usage:
%   maskPath = make_group_gm_mask(bidsPath)
%   maskPath = make_group_gm_mask(bidsPath, 0.5)
%   maskPath = make_group_gm_mask(bidsPath, 0.5, [2 2 2])
%
% Inputs:
%   bidsPath  — BIDS root directory
%   threshold — GM probability threshold for binarisation (default: 0.5)
%   voxSize   — output voxel size in mm (default: [2 2 2])
%
% Authors: Daniel Janko
% Date: 2026

if nargin < 2 || isempty(threshold); threshold = 0.5;       end
if nargin < 3 || isempty(voxSize);   voxSize   = [2 2 2];   end

%% -------------------------------------------------------------------------
%  Read subject list from participants.tsv
%% -------------------------------------------------------------------------

subLabels = mega_subjects(bidsPath);   % rawdata/participants.tsv, 'sub-' prefix handled

fprintf('Subjects from participants.tsv: %d\n', numel(subLabels));

spm('defaults', 'fmri');
spm_jobman('initcfg');

outDir   = fullfile(bidsPath, 'derivatives', 'secondlevelFinal', 'masks');
if ~exist(outDir, 'dir'); mkdir(outDir); end

maskPath = fullfile(outDir, sprintf('group_gm_mask_thr%02d.nii', round(threshold * 100)));

if exist(maskPath, 'file')
    fprintf('Group GM mask already exists — reusing:\n  %s\n', maskPath);
    return;
end

bb = [-78 -112 -70; 78 76 85];

%% -------------------------------------------------------------------------
%  Step 1: normalise each subject's c1 to MNI
%% -------------------------------------------------------------------------

wc1Files = {};

for s = 1:numel(subLabels)
    subLabel = subLabels{s};
    prepDir  = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);

    % Locate c1
    c1Hits = dir(fullfile(prepDir, 'c1*.nii'));
    if isempty(c1Hits)
        warning('[%s] No c1*.nii found in %s — skipping.', subLabel, prepDir);
        continue;
    end
    c1File = fullfile(c1Hits(1).folder, c1Hits(1).name);

    % Locate y_ (prefer rsub-based field, consistent with normalise_contrasts)
    yPref = fullfile(prepDir, ['y_r' subLabel '_T1w.nii']);
    yAlt  = fullfile(prepDir, ['y_'  subLabel '_T1w.nii']);
    if exist(yPref, 'file')
        yFile = yPref;
    elseif exist(yAlt, 'file')
        yFile = yAlt;
    else
        hits = dir(fullfile(prepDir, 'y_*.nii'));
        if isempty(hits)
            warning('[%s] No y_*.nii found — skipping.', subLabel);
            continue;
        end
        yFile = fullfile(hits(1).folder, hits(1).name);
        warning('[%s] Using fallback y_: %s', subLabel, hits(1).name);
    end

    % Output wc1 path
    [c1Dir, c1Name, c1Ext] = fileparts(c1File);
    wc1File = fullfile(c1Dir, ['w' c1Name c1Ext]);

    if ~exist(wc1File, 'file')
        fprintf('[%s] Normalising c1 to MNI...\n', subLabel);
        normJob{1}.spm.spatial.normalise.write.subj.def      = {yFile};
        normJob{1}.spm.spatial.normalise.write.subj.resample = {c1File};
        normJob{1}.spm.spatial.normalise.write.woptions.bb     = bb;
        normJob{1}.spm.spatial.normalise.write.woptions.vox    = voxSize;
        normJob{1}.spm.spatial.normalise.write.woptions.interp = 4;
        normJob{1}.spm.spatial.normalise.write.woptions.prefix = 'w';
        spm_jobman('run', normJob);
        clear normJob;
    else
        fprintf('[%s] wc1 already exists — reusing.\n', subLabel);
    end

    if exist(wc1File, 'file')
        wc1Files{end+1} = wc1File; %#ok<AGROW>
    else
        warning('[%s] wc1 not found after normalisation: %s', subLabel, wc1File);
    end
end

if isempty(wc1Files)
    error('No normalised c1 maps available. Check that segment_t1w has been run for all subjects.');
end

fprintf('\nCollected %d wc1 maps. Computing group average...\n', numel(wc1Files));
incLabels = regexp(wc1Files, 'sub-[^\\/]+', 'match', 'once');
skipLabels = setdiff(subLabels, incLabels, 'stable');
mega_subject_report(fullfile(outDir, sprintf('group_gm_mask_thr%02d_subjects.tsv', ...
    round(threshold * 100))), bidsPath, incLabels, skipLabels, ...
    repmat({'no c1 map or no deformation field (run segment_t1w)'}, size(skipLabels)));

%% -------------------------------------------------------------------------
%  Step 2: average normalised GM maps
%% -------------------------------------------------------------------------

Vref  = spm_vol(wc1Files{1});
Ysum  = zeros(Vref.dim);

for f = 1:numel(wc1Files)
    Yt   = spm_read_vols(spm_vol(wc1Files{f}));
    Yt(isnan(Yt)) = 0;
    Ysum = Ysum + Yt;
end

Ymean = Ysum / numel(wc1Files);

%% -------------------------------------------------------------------------
%  Step 3: threshold and save
%% -------------------------------------------------------------------------

Ymask = single(Ymean >= threshold);

Vout         = Vref;
Vout.fname   = maskPath;
Vout.dt      = [spm_type('uint8') 0];
Vout.descrip = sprintf('Group GM mask (n=%d, thr=%.2f)', numel(wc1Files), threshold);
spm_write_vol(Vout, Ymask);

fprintf('Group GM mask written: %d voxels (threshold=%.2f, n=%d subjects)\n  %s\n', ...
    sum(Ymask(:) > 0), threshold, numel(wc1Files), maskPath);

end

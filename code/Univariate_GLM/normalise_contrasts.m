function normalise_contrasts(subNum, bidsPath, analysisTypes, voxSize)
% NORMALISE_CONTRASTS  Warp native-space first-level contrast images to MNI.
%
% Takes con_*.nii files produced by a first-level GLM that was run on
% native-space functional data, and normalises them to MNI space using
% the forward deformation field (y_*.nii) from segment_t1w.m.
%
% Output files are written with a 'w' prefix (wcon_*.nii) into the same
% directory as the originals, so glm_secondlevel_univariate.m can find
% them by looking for wcon_XXXX.nii.
%
% Usage:
%   normalise_contrasts(subNum, bidsPath)
%   normalise_contrasts(subNum, bidsPath, {'cue','feedback'})
%   normalise_contrasts(subNum, bidsPath, {'cue'}, [2 2 2])
%
% Inputs:
%   subNum        — subject number (integer) or string label (e.g. 'cp34')
%   bidsPath      — BIDS root directory (string)
%   analysisTypes — cell array of GLM subdirectories to process
%                   Default: {'cue','feedback','swap_fb_vs_cue',
%                             'success','pm_surprise'}
%   voxSize       — output voxel size [x y z] in mm. Default: [2 2 2].
%
% Output:
%   derivatives/firstlevel/<subLabel>/<aType>/wcon_XXXX.nii
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Parse inputs
%% -------------------------------------------------------------------------
% Ensure SPM12 is initialised

if nargin < 3 || isempty(analysisTypes)
    analysisTypes = {'cue', 'feedback', 'swap_fb_vs_cue', 'success', 'pm_surprise'};
end
if nargin < 4 || isempty(voxSize)
    voxSize = [2 2 2];
end

if ischar(analysisTypes)
    analysisTypes = {analysisTypes};
end

%% -------------------------------------------------------------------------
%  SPM setup
%% -------------------------------------------------------------------------

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

fprintf('=== Normalise contrasts: %s ===\n', subLabel);

%% -------------------------------------------------------------------------
%  Locate deformation field
%
%  normalise_dartel.m segments rsub-XX_T1w.nii (resliced to mean functional
%  space) and writes y_rsub-XX_T1w.nii. This y_ is in the same voxel space
%  as the con_*.nii files (both derived from the mean functional space), so
%  it is the correct deformation field for this normalisation step.
%
%  Search order:
%    1. y_rsub-<subLabel>_T1w.nii   — from normalise_dartel (preferred)
%    2. y_<subLabel>_T1w.nii        — from segment_t1w on non-resliced T1w
%    3. Any y_*.nii                 — fallback with warning
%% -------------------------------------------------------------------------

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);

% Preferred: y_ estimated from the resliced (mean-functional-space) T1w
yPref = fullfile(prepDir, ['y_r' subLabel '_T1w.nii']);
yAlt  = fullfile(prepDir, ['y_'  subLabel '_T1w.nii']);

if exist(yPref, 'file')
    yFile = yPref;
    fprintf('Deformation field (rsub, preferred): %s\n', yFile);
elseif exist(yAlt, 'file')
    yFile = yAlt;
    fprintf('Deformation field (sub, fallback): %s\n', yFile);
    warning(['Using y_%s_T1w.nii instead of the preferred y_r%s_T1w.nii.\n' ...
             'con_*.nii files are in mean-functional space; this field was\n' ...
             'estimated from the non-resliced T1w and may introduce a small\n' ...
             'misalignment. Re-run normalise_dartel to regenerate the preferred field.'], ...
             subLabel, subLabel);
else
    % Last resort: glob
    yHits = dir(fullfile(prepDir, 'y_*.nii'));
    if isempty(yHits)
        error(['No forward deformation field (y_*.nii) found in:\n  %s\n' ...
               'Run normalise_dartel first.'], prepDir);
    end
    yFile = fullfile(yHits(1).folder, yHits(1).name);
    warning(['No expected y_ file found; falling back to: %s\n' ...
             'This may produce incorrect results. Run normalise_dartel first.'], yFile);
    if numel(yHits) > 1
        warning('Multiple y_*.nii files found; using first alphabetically.');
    end
end

%% -------------------------------------------------------------------------
%  Standard MNI bounding box
%% -------------------------------------------------------------------------

bb = [-78 -112 -70; 78 76 85];

%% -------------------------------------------------------------------------
%  Loop over analysis types
%% -------------------------------------------------------------------------

for aIdx = 1:numel(analysisTypes)
    aType  = analysisTypes{aIdx};
    % All native-space first levels live in derivatives/firstlevelIndividual
    % (univariate, parametric and pm_seltime GLMs all write there). The folder
    % is taken from the analysis type, never hard-coded.
    aDir   = fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', subLabel, aType);
    if ~exist(aDir, 'dir')
        fprintf('\n[%s] Directory not found — skipping: %s\n', aType, aDir);
        continue;
    end

    % Find all con_*.nii (skip wcon_* to avoid double-normalising)
    conHits = dir(fullfile(aDir, 'con_*.nii'));
    if isempty(conHits)
        fprintf('\n[%s] No con_*.nii files found — skipping.\n', aType);
        continue;
    end

    fprintf('\n[%s] Found %d contrast image(s).\n', aType, numel(conHits));

    % Build cell array of full paths (volume 1 of each)
    conFiles = cell(numel(conHits), 1);
    for i = 1:numel(conHits)
        conFiles{i} = fullfile(conHits(i).folder, conHits(i).name);
    end

    % Remove pre-existing wcon_* to avoid stale files confusing SPM
    wconHits = dir(fullfile(aDir, 'wcon_*.nii'));
    for i = 1:numel(wconHits)
        delete(fullfile(wconHits(i).folder, wconHits(i).name));
    end

    % --- SPM Normalise: Write batch ---
    normJob = {};
    normJob{1}.spm.spatial.normalise.write.subj.def     = {yFile};
    normJob{1}.spm.spatial.normalise.write.subj.resample = conFiles;
    normJob{1}.spm.spatial.normalise.write.woptions.bb   = bb;
    normJob{1}.spm.spatial.normalise.write.woptions.vox  = voxSize;
    normJob{1}.spm.spatial.normalise.write.woptions.interp = 4;   % 4th-degree B-spline
    normJob{1}.spm.spatial.normalise.write.woptions.prefix = 'w';
    spm_jobman('run', normJob);

    % Verify
    nOk = 0;
    for i = 1:numel(conHits)
        [~, cname, cext] = fileparts(conHits(i).name);
        wFile = fullfile(aDir, ['w' cname cext]);
        if exist(wFile, 'file')
            nOk = nOk + 1;
        else
            warning('[%s] Expected normalised file not found: %s', aType, wFile);
        end
    end
    fprintf('  Normalised %d / %d images → wcon_*.nii in %s\n', ...
            nOk, numel(conHits), aDir);
end

fprintf('\n=== Normalise contrasts complete for %s ===\n', subLabel);

end

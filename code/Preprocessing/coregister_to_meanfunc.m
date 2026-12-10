function coregister_to_meanfunc(subNum, bidsPath)
% COREGISTER_TO_MEANFUNC  Coregister all images to the mean functional volume.
%
% The mean functional (sub-XX_meanfunc.nii) created by preprocess_fmri.m is
% used as the fixed reference. All other images are coregistered to it:
%
%   1. T1w anatomical  → Coregister: Estimate
%        Updates the T1w voxel-to-world header in place (no reslice). The
%        T1w is then resliced to functional resolution for quality checking.
%        Resliced output: r<subLabel>_T1w.nii
%
%   2. Functional runs (a*_bold.nii)  → Realign: Reslice
%        Uses the motion parameters already estimated by preprocess_fmri.m
%        (stored in each volume's .mat header) to reslice all volumes to the
%        mean functional space. Output: r<a*_bold>.nii per run.
%
% Output prefix convention:
%   'r'   — coregistered / resliced to mean functional space
%           (e.g. rasub-XX_task-mega_run-01_bold.nii)
%
% This prefix is distinct from MNI-normalised files ('mni', 'smni') produced
% by normalise_dartel.m, both of which live in the same derivatives folder.
%
% Run order:
%   preprocess_fmri.m  →  coregister_to_meanfunc.m  →  normalise_dartel.m
%
% Usage (cluster):
%   coregister_to_meanfunc(subNum, bidsPath)
%
% Inputs:
%   subNum   - subject ID (integer or alphanumeric string, e.g. 'xq51')
%   bidsPath - BIDS root directory (string)
%
% Dependencies: SPM12.
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Setup
%% -------------------------------------------------------------------------

% Ensure SPM12 is initialised

if ~exist('spm', 'file')
    error('SPM12 not found on the MATLAB path. Add SPM12 before running.');
end

spmPath = fileparts(which('spm'));
if ~exist('cfg_util', 'file')
    addpath(genpath(spmPath));
end

spm('defaults', 'fmri');
spm_jobman('initcfg');

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = ['sub-' char(subNum)];
end

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
if ~exist(prepDir, 'dir')
    error('Preprocessing directory not found: %s\nRun preprocess_fmri.m first.', prepDir);
end

%% -------------------------------------------------------------------------
%  Locate mean functional (reference — fixed, not moved)
%% -------------------------------------------------------------------------

meanFuncFile = fullfile(prepDir, [subLabel '_meanfunc.nii']);
if ~exist(meanFuncFile, 'file')
    % Fallback: look for any mean*.nii in the prep directory
    cands = dir(fullfile(prepDir, 'mean*.nii'));
    if isempty(cands)
        error(['Mean functional not found: %s\n' ...
               'Run preprocess_fmri.m first (realignment step writes this file).'], ...
               meanFuncFile);
    end
    meanFuncFile = fullfile(cands(1).folder, cands(1).name);
    fprintf('Mean functional (found by search): %s\n', meanFuncFile);
else
    fprintf('Mean functional: %s\n', meanFuncFile);
end

%% -------------------------------------------------------------------------
%  Locate T1w
%% -------------------------------------------------------------------------

t1File = fullfile(prepDir, [subLabel '_T1w.nii']);
if ~exist(t1File, 'file')
    t1Cand = dir(fullfile(bidsPath, 'rawdata', subLabel, 'anat', [subLabel '_T1w.nii*']));
    if isempty(t1Cand)
        error('T1w not found for %s.\nChecked:\n  %s\n  %s/anat/', ...
            subLabel, t1File, fullfile(bidsPath, subLabel));
    end
    srcPath = fullfile(t1Cand(1).folder, t1Cand(1).name);
    if strcmpi(srcPath(end-2:end), '.gz')
        fprintf('Decompressing T1w...\n');
        gunzip(srcPath, prepDir);
        t1File = fullfile(prepDir, strrep(t1Cand(1).name, '.gz', ''));
    else
        copyfile(srcPath, prepDir);
        t1File = fullfile(prepDir, t1Cand(1).name);
    end
end
fprintf('T1w: %s\n', t1File);

%% -------------------------------------------------------------------------
%  Locate STC-corrected functional runs
%% -------------------------------------------------------------------------

funcFiles = dir(fullfile(prepDir, 'a*_bold.nii'));
if isempty(funcFiles)
    error('No STC-corrected functional files (a*_bold.nii) found in %s.\nRun preprocess_fmri.m first.', prepDir);
end
[~, sortIdx] = sort({funcFiles.name});
funcFiles    = funcFiles(sortIdx);
nRuns        = numel(funcFiles);
fprintf('Found %d functional run(s).\n', nRuns);

%% -------------------------------------------------------------------------
%  Step 1: Coregister T1w → mean functional (Estimate only)
%
%  SPM Coregister: Estimate modifies the voxel-to-world matrix stored in the
%  T1w NIfTI header (and the associated .mat sidecar if present). No new
%  image file is written. This ensures that subsequent segmentation in
%  normalise_dartel.m uses a T1w that is aligned to the functional space.
%% -------------------------------------------------------------------------

fprintf('\nStep 1: Coregistering T1w → mean functional (estimate)...\n');

matlabbatch{1}.spm.spatial.coreg.estimate.ref    = {[meanFuncFile ',1']};
matlabbatch{1}.spm.spatial.coreg.estimate.source = {[t1File ',1']};
matlabbatch{1}.spm.spatial.coreg.estimate.other  = {''};
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.sep      = [4 2];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.tol      = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.fwhm     = [7 7];

spm_jobman('run', matlabbatch);
clear matlabbatch;
fprintf('  T1w header updated (coregistered to mean functional).\n');

%% -------------------------------------------------------------------------
%  Step 2: Reslice T1w to functional space
%
%  Writes r<subLabel>_T1w.nii at functional resolution. Used for:
%    - Visual quality-check of T1w → functional alignment
%    - Reference anatomy for normalise_dartel.m (optional; DARTEL uses the
%      updated header from Step 1, not necessarily a resliced image)
%% -------------------------------------------------------------------------

fprintf('\nStep 2: Reslicing T1w to functional resolution...\n');

rT1wFile = fullfile(prepDir, ['r' subLabel '_T1w.nii']);

matlabbatch{1}.spm.spatial.coreg.write.ref    = {[meanFuncFile ',1']};
matlabbatch{1}.spm.spatial.coreg.write.source = {[t1File ',1']};
matlabbatch{1}.spm.spatial.coreg.write.roptions.interp  = 4;
matlabbatch{1}.spm.spatial.coreg.write.roptions.wrap    = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.write.roptions.mask    = 0;
matlabbatch{1}.spm.spatial.coreg.write.roptions.prefix  = 'r';

spm_jobman('run', matlabbatch);
clear matlabbatch;

if exist(rT1wFile, 'file')
    fprintf('  Resliced T1w: %s\n', rT1wFile);
else
    % SPM writes to the source image's folder; find it
    found = dir(fullfile(prepDir, 'r*_T1w.nii'));
    if ~isempty(found)
        fprintf('  Resliced T1w: %s\n', fullfile(found(1).folder, found(1).name));
    else
        warning('Resliced T1w not found in %s. Check Step 2 output.', prepDir);
    end
end

%% -------------------------------------------------------------------------
%  Step 3: Reslice functional runs → mean functional space
%
%  Uses Coregister: Estimate & Reslice with the mean functional as ref.
%  The explicit 'ref' field eliminates the voxel-grid ambiguity that
%  affects Realign: Write (which derives its output space from the first
%  image's .mat sidecar, potentially causing dimension mismatches).
%
%  source  = mean functional (coregistered to itself → identity transform)
%  other   = all functional volumes (resliced with that same transform)
%
%  Because source == ref the estimation is trivially identity; the step
%  therefore acts as a pure reslice of the functional volumes into the
%  mean functional's voxel grid.
%  Output prefix: 'r'  →  r<a*_bold>.nii
%% -------------------------------------------------------------------------

fprintf('\nStep 3: Reslicing functional runs to mean functional space...\n');

allScans = {};
for r = 1:nRuns
    fpath = fullfile(funcFiles(r).folder, funcFiles(r).name);
    V     = spm_vol(fpath);
    for v = 1:numel(V)
        allScans{end+1} = sprintf('%s,%d', fpath, v); %#ok<AGROW>
    end
end
fprintf('  Total volumes to reslice: %d\n', numel(allScans));

matlabbatch{1}.spm.spatial.coreg.estwrite.ref              = {[meanFuncFile ',1']};
matlabbatch{1}.spm.spatial.coreg.estwrite.source           = {[meanFuncFile ',1']};
matlabbatch{1}.spm.spatial.coreg.estwrite.other            = allScans(:);
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.sep      = [4 2];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.tol      = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estwrite.eoptions.fwhm     = [7 7];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.interp   = 4;
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.wrap     = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.mask     = 0;
matlabbatch{1}.spm.spatial.coreg.estwrite.roptions.prefix   = 'r';

spm_jobman('run', matlabbatch);
clear matlabbatch;

% Report output files
fprintf('  Resliced functional files (r prefix):\n');
for r = 1:nRuns
    [fd, fn, fext] = fileparts(fullfile(funcFiles(r).folder, funcFiles(r).name));
    rFile = fullfile(fd, ['r' fn fext]);
    if exist(rFile, 'file')
        V = spm_vol(rFile);
        fprintf('    Run %d: %s  (%d vols)\n', r, rFile, numel(V));
    else
        warning('Expected resliced file not found: %s', rFile);
    end
end

%% -------------------------------------------------------------------------
%  Summary
%% -------------------------------------------------------------------------

fprintf('\nCoregistration complete for %s.\n', subLabel);
fprintf('Output files (all in %s):\n', prepDir);
fprintf('  r%s_T1w.nii          — T1w resliced to functional resolution\n', subLabel);
fprintf('  r<a*_bold>.nii       — functional runs resliced to mean func space\n');
fprintf('\nNext steps:\n');
fprintf('  1. Inspect alignment: check r%s_T1w.nii overlaid on mean functional.\n', subLabel);
fprintf('  2. Run normalise_dartel.m for MNI normalisation.\n');
fprintf('  3. Run coregister_rois.m to align ROI masks to functional space.\n');

end  % function coregister_to_meanfunc

function smooth_individual(subNum, bidsPath)
% This function smooths the functional data that have been coregistered to
% the mean functional space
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

% Ensure SPM subdirectories are on the path so spm_jobman works correctly.
% cfg_util.m (needed by the batch system) lives in spm/matlabbatch/.
spmPath = fileparts(which('spm'));
if ~exist('cfg_util', 'file')
    addpath(genpath(spmPath));
end

spm('defaults', 'fmri');
spm_jobman('initcfg');

if isnumeric(subNum); subLabel = sprintf('sub-%02d', subNum); else; subLabel = ['sub-' char(subNum)]; end
prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
if ~exist(prepDir, 'dir'); mkdir(prepDir); end

%% -------------------------------------------------------------------------
%  Locate mean-registered functional runs
%% -------------------------------------------------------------------------

funcFiles = dir(fullfile(prepDir, 'r*_bold.nii'));
if isempty(funcFiles)
    error('No STC-corrected functional files (a*_bold.nii) found in %s.\nRun preprocess_fmri.m first.', prepDir);
end
[~, sortIdx] = sort({funcFiles.name});
funcFiles    = funcFiles(sortIdx);
nRuns        = numel(funcFiles);
fprintf('Found %d functional run(s).\n', nRuns);


%% -------------------------------------------------------------------------
%  Step 1: Smooth coregistered functionals (2 mm FWHM)
%  Prefix: 's'  →  sr<a*_bold>.nii
%% -------------------------------------------------------------------------

fprintf('\nStep 1: Smoothing mean-registered functionals (2 mm FWHM)...\n');

smoothScans = {};
for r = 1:nRuns
    [fd, fn, fext] = fileparts(fullfile(funcFiles(r).folder, funcFiles(r).name));
    mniFile = fullfile(fd, [fn fext]);
    if ~exist(mniFile, 'file')
        warning('Mean-registered file not found — skipping: %s', mniFile);
        continue;
    end
    V = spm_vol(mniFile);
    for v = 1:numel(V)
        smoothScans{end+1} = sprintf('%s,%d', mniFile, v); %#ok<AGROW>
    end
end

if isempty(smoothScans)
    error('No mean-registered files found to smooth.');
end
fprintf('  Smoothing %d volumes...\n', numel(smoothScans));

matlabbatch{1}.spm.spatial.smooth.data   = smoothScans';
matlabbatch{1}.spm.spatial.smooth.fwhm   = [2 2 2];
matlabbatch{1}.spm.spatial.smooth.dtype  = 0;
matlabbatch{1}.spm.spatial.smooth.im     = 0;
matlabbatch{1}.spm.spatial.smooth.prefix = 's';

spm_jobman('run', matlabbatch);
clear matlabbatch;

fprintf('  Smoothing complete');
fprintf('%d run(s) processed.\n', nRuns);

end  % function normalise_dartel
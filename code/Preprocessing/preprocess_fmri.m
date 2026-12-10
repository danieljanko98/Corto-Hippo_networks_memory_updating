function preprocess_fmri(subNum, bidsPath)
% PREPROCESS_FMRI  fMRI preprocessing for the Memory Game experiment.
%
% Performs slice-timing correction, motion parameter estimation, and
% realignment of all functional runs to the mean volume of the first run.
% Motion correction is NOT applied (data already corrected online at 7T).
% Output is written to bidsPath/derivatives/preprocessing/sub-XX/.
%
% The pipeline follows the approach of Koster et al. (2018) and is designed
% for 7T data acquired with the following parameters:
%   TR = 2000 ms, TE = 22 ms, slices = 81, resolution = 1 mm isotropic.
%
% Usage (cluster):
%   preprocess_fmri(subNum, bidsPath)
%
% Inputs:
%   subNum   - subject ID ('xq51' or 'sub-xq51') or number (1 -> 'sub-01')
%   bidsPath - PROJECT root (the folder holding rawdata/ and derivatives/).
%              Raw BOLD is read from <root>/rawdata/<sub>/func and output is
%              written to <root>/derivatives/preprocessing/<sub>, the same
%              layout every later script uses, so nothing has to be moved.
%
% Dependencies: SPM12 must be on the MATLAB path.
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
spm('defaults', 'fmri');
spm_jobman('initcfg');

% Build subject label (BIDS convention)
if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = char(subNum);
    if ~strncmp(subLabel, 'sub-', 4); subLabel = ['sub-' subLabel]; end
end

% Directories
funcDir  = fullfile(bidsPath, 'rawdata', subLabel, 'func');
outDir   = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
if ~exist(outDir, 'dir'); mkdir(outDir); end

%% -------------------------------------------------------------------------
%  Discover functional runs (BIDS naming)
%% -------------------------------------------------------------------------

% Expect files: sub-XX_task-memorygame_run-N_bold.nii(.gz)
boldFiles = dir(fullfile(funcDir, [subLabel '_task-mega_run-*_bold.nii*']));
if isempty(boldFiles)
    error('No BOLD files found for %s in %s', subLabel, funcDir);
end

% Sort by run number to ensure correct ordering
[~, sortIdx] = sort({boldFiles.name});
boldFiles    = boldFiles(sortIdx);
nRuns        = numel(boldFiles);
fprintf('Found %d functional runs for %s.\n', nRuns, subLabel);

%% -------------------------------------------------------------------------
%  Step 1: Decompress .nii.gz if needed, copy to derivatives
%% -------------------------------------------------------------------------

funcPaths = cell(1, nRuns);
for r = 1:nRuns
    srcFile = fullfile(boldFiles(r).folder, boldFiles(r).name);

    % Decompress gz if needed
    if endsWith(boldFiles(r).name, '.gz')
        fprintf('Decompressing run %d...\n', r);
        gunzip(srcFile, outDir);
        funcPaths{r} = fullfile(outDir, strrep(boldFiles(r).name, '.gz', ''));
    else
        % Copy to derivatives so originals are untouched (overwrite if exists)
        destFile = fullfile(outDir, boldFiles(r).name);
        copyfile(srcFile, destFile);
        funcPaths{r} = destFile;
    end
end

%% -------------------------------------------------------------------------
%  Step 2: Slice-timing correction
%  TR = 2000 ms, 81 slices, MultibandAccelerationFactor = 3 (3 bands × 27).
%  Slice timings are read directly from the BIDS JSON sidecar — do NOT use
%  a hardcoded interleaved order; MB acquisition makes that incorrect.
%  Reference slice: the slice whose acquisition time is closest to TR/2.
%% -------------------------------------------------------------------------

% Acquisition parameters
TR      = 2.0;    % seconds
nSlices = 81;
TA      = TR - TR/nSlices;  % conventional fallback; not used when so = timings

% Read SliceTiming from the BIDS JSON sidecar of the first run
% (timing is identical across runs for this protocol)
jsonName     = regexprep(boldFiles(1).name, '\.nii(\.gz)?$', '.json');
jsonFile     = fullfile(funcDir, jsonName);
if ~exist(jsonFile, 'file')
    error('BIDS JSON sidecar not found: %s\nCannot determine slice timing.', jsonFile);
end
jsonData     = jsondecode(fileread(jsonFile));
sliceTimes_s = double(jsonData.SliceTiming(:));   % seconds, one value per slice

% Convert to ms — SPM STC expects timing values in ms when so is non-integer
so_ms        = sliceTimes_s * 1000;

% Reference slice: timing value (ms) closest to TR/2
[~, refIdx]      = min(abs(sliceTimes_s - TR/2));
refSlice_ms      = so_ms(refIdx);

fprintf('SliceTiming read from JSON (%d values). RefSlice = %.1f ms (spatial slice %d).\n', ...
    numel(so_ms), refSlice_ms, refIdx);
fprintf('Running slice-timing correction...\n');

% Build SPM batch for STC
stcJobs = {};
for r = 1:nRuns
    V     = spm_vol(funcPaths{r});
    nVols = numel(V);

    % Collect all volume paths for this run
    scans = cell(nVols, 1);
    for v = 1:nVols
        scans{v} = sprintf('%s,%d', funcPaths{r}, v);
    end

    stcJobs{end+1}.spm.temporal.st.scans    = {scans};
    stcJobs{end}.spm.temporal.st.nslices    = nSlices;
    stcJobs{end}.spm.temporal.st.tr         = TR;
    stcJobs{end}.spm.temporal.st.ta         = TA;
    stcJobs{end}.spm.temporal.st.so         = so_ms';
    stcJobs{end}.spm.temporal.st.refslice   = refSlice_ms;
    stcJobs{end}.spm.temporal.st.prefix     = 'a';  % 'a' = STC-corrected
end

spm_jobman('run', stcJobs);

% Update funcPaths to point to STC-corrected files (prefixed with 'a')
for r = 1:nRuns
    [fdir, fname, fext] = fileparts(funcPaths{r});
    funcPaths{r} = fullfile(fdir, ['a' fname fext]);
end
fprintf('Slice-timing correction done.\n');

%% -------------------------------------------------------------------------
%  Step 3: Realignment — estimate motion parameters (DO NOT reslice)
%  Data are already motion- and distortion-corrected online at the scanner.
%  We estimate motion parameters to use as nuisance regressors in the GLM.
%
%  All runs are realigned to the mean of the first run (resliced for mean
%  only). Individual volumes are NOT resliced here.
%% -------------------------------------------------------------------------

fprintf('Estimating motion parameters...\n');

% Build per-run session cell — SPM writes one rp_*.txt per session,
% giving separate motion parameters for each run.
realignJob{1}.spm.spatial.realign.estwrite.data = {};
for r = 1:nRuns
    V     = spm_vol(funcPaths{r});
    nVols = numel(V);
    scans = cell(nVols, 1);
    for v = 1:nVols
        scans{v} = sprintf('%s,%d', funcPaths{r}, v);
    end
    realignJob{1}.spm.spatial.realign.estwrite.data{r} = scans;
end
realignJob{1}.spm.spatial.realign.estwrite.eoptions.quality  = 0.9;
realignJob{1}.spm.spatial.realign.estwrite.eoptions.sep      = 4;
realignJob{1}.spm.spatial.realign.estwrite.eoptions.fwhm     = 5;
realignJob{1}.spm.spatial.realign.estwrite.eoptions.rtm      = 1;   % register to mean
realignJob{1}.spm.spatial.realign.estwrite.eoptions.interp   = 4;   % 4th-degree B-spline
realignJob{1}.spm.spatial.realign.estwrite.eoptions.wrap     = [0 0 0];
realignJob{1}.spm.spatial.realign.estwrite.eoptions.weight   = '';
realignJob{1}.spm.spatial.realign.estwrite.roptions.which    = [0 1]; % mean only, no reslice
realignJob{1}.spm.spatial.realign.estwrite.roptions.interp   = 4;
realignJob{1}.spm.spatial.realign.estwrite.roptions.wrap     = [0 0 0];
realignJob{1}.spm.spatial.realign.estwrite.roptions.mask     = 1;
realignJob{1}.spm.spatial.realign.estwrite.roptions.prefix   = 'r';

spm_jobman('run', realignJob);
fprintf('Motion estimation done.\n');

% The mean functional image (of first run) is written to the directory of
% the STC-corrected first run with prefix 'mean'.
[fdir, ~, ~] = fileparts(funcPaths{1});
meanFuncFile  = fullfile(fdir, ['mean' 'a' strrep(boldFiles(1).name, '.gz', '')]);

% If the mean file has a different name, find it
if ~exist(meanFuncFile, 'file')
    meanCandidates = dir(fullfile(fdir, 'mean*.nii'));
    if ~isempty(meanCandidates)
        meanFuncFile = fullfile(meanCandidates(1).folder, meanCandidates(1).name);
    end
end
fprintf('Mean functional image: %s\n', meanFuncFile);

% Copy mean functional to derivatives output
meanFuncOut = fullfile(outDir, [subLabel '_meanfunc.nii']);
if ~strcmp(meanFuncFile, meanFuncOut)
    copyfile(meanFuncFile, meanFuncOut);
end

% Also copy motion parameter files (.txt) to derivatives
rpFiles = dir(fullfile(fdir, 'rp_*.txt'));
for f = 1:numel(rpFiles)
    destRP = fullfile(outDir, rpFiles(f).name);
    if ~strcmp(fullfile(rpFiles(f).folder, rpFiles(f).name), destRP)
        copyfile(fullfile(rpFiles(f).folder, rpFiles(f).name), destRP);
    end
end
fprintf('Motion parameter files saved to %s.\n', outDir);

%% -------------------------------------------------------------------------
%  Step 4: For analyses requiring MNI space (prereg2, H1/H2/H3):
%          Coregister T1w to mean functional, then segment and normalise
%          using DARTEL. This is run via a separate function
%          (normalise_dartel.m) to allow independent execution.
%  NOTE:   This step is NOT needed for the ROI-based RSA analyses (prereg1
%          H2-H4), which operate in native space.
%% -------------------------------------------------------------------------

fprintf('\nPreprocessing complete for %s.\n', subLabel);
fprintf('Next steps:\n');
fprintf('  1. Run coregister_rois.m to align hippocampal subfield masks.\n');
fprintf('  2. For normalised analyses, run normalise_dartel.m.\n');
fprintf('  3. Run glm_firstlevel_univariate.m for 1st-level GLM.\n');

end  % function preprocess_fmri


%% =========================================================================
%  Helper
%% =========================================================================

function tf = endsWith(str, suffix)
% Case-sensitive suffix test (replaces endsWith for older MATLAB versions)
tf = numel(str) >= numel(suffix) && strcmp(str(end-numel(suffix)+1:end), suffix);
end

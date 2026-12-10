function segment_t1w(subNum, bidsPath, varargin)
% SEGMENT_T1W  Unified segmentation of the coregistered T1w (Methods:
%              Preprocessing).
%
% Segments r<sub>_T1w.nii - the T1w coregistered to the mean functional and
% resliced onto the functional grid by coregister_to_meanfunc.m - with SPM12's
% six-tissue prior probability maps:
%   light bias regularisation (0.001), 60 mm bias FWHM,
%   Markov-random-field cleanup, standard cleanup, MNI affine regularisation.
%
% Written to derivatives/preprocessing/<sub>/:
%   c1r<sub>_T1w.nii, c2r..., c3r...   native grey matter, white matter, CSF
%   y_r<sub>_T1w.nii                   forward deformation field (native -> MNI)
%
% Because the input already sits on the mean-functional grid, the tissue maps
% can be used directly as the grey-matter / brain mask for the first-level
% GLMs and the single-trial extraction, and the deformation field warps
% first-level contrast images and c1 maps to MNI (normalise_contrasts.m,
% make_group_gm_mask.m) and MNI ROIs back to native space (create_peak_masks.m,
% make_intersection_mask.m).
%
% Usage:
%   segment_t1w('xq51', '/data/projects/mega')
%   segment_t1w('xq51', bidsPath, 'overwrite', true)
%
% Replaces the segmentation step of the former normalise_dartel.m, which also
% normalised the functional images (not part of the Methods).
%
% Daniel Janko, 2026

p = inputParser;
addParameter(p, 'overwrite', false, @islogical);
parse(p, varargin{:});
opt = p.Results;

if ~exist('spm', 'file'); error('SPM12 not found on the MATLAB path.'); end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

if isnumeric(subNum)
    subLabel = sprintf('sub-%02d', subNum);
else
    subLabel = char(subNum);
    if ~strncmp(subLabel, 'sub-', 4); subLabel = ['sub-' subLabel]; end
end
prepDir = fullfile(char(bidsPath), 'derivatives', 'preprocessing', subLabel);

t1File = fullfile(prepDir, ['r' subLabel '_T1w.nii']);
assert(exist(t1File, 'file') == 2, ...
    ['Resliced, coregistered T1w not found: %s\n' ...
     'Run coregister_to_meanfunc.m for this subject first.'], t1File);

[t1dir, t1name] = fileparts(t1File);
yField = fullfile(t1dir, ['y_' t1name '.nii']);
c1File = fullfile(t1dir, ['c1' t1name '.nii']);
if exist(yField, 'file') && exist(c1File, 'file') && ~opt.overwrite
    fprintf('[%s] Segmentation already present - skipping (overwrite=false).\n', subLabel);
    return;
end

spmPath = fileparts(which('spm'));
tpmFile = fullfile(spmPath, 'tpm', 'TPM.nii');
assert(exist(tpmFile, 'file') == 2, 'SPM12 TPM.nii not found: %s', tpmFile);

fprintf('[%s] Segmenting %s\n', subLabel, t1File);
matlabbatch = {};
matlabbatch{1}.spm.spatial.preproc.channel.vols     = {[t1File ',1']};
matlabbatch{1}.spm.spatial.preproc.channel.biasreg  = 0.001;
matlabbatch{1}.spm.spatial.preproc.channel.biasfwhm = 60;
matlabbatch{1}.spm.spatial.preproc.channel.write    = [0 0];
ngaus = [1 1 2 3 4 2];
for k = 1:6
    matlabbatch{1}.spm.spatial.preproc.tissue(k).tpm    = {sprintf('%s,%d', tpmFile, k)};
    matlabbatch{1}.spm.spatial.preproc.tissue(k).ngaus  = ngaus(k);
    matlabbatch{1}.spm.spatial.preproc.tissue(k).native = [double(k <= 3) 0];  % c1-c3 native
    matlabbatch{1}.spm.spatial.preproc.tissue(k).warped = [0 0];
end
matlabbatch{1}.spm.spatial.preproc.warp.mrf     = 1;
matlabbatch{1}.spm.spatial.preproc.warp.cleanup = 1;
matlabbatch{1}.spm.spatial.preproc.warp.reg     = [0 0.001 0.5 0.05 0.2];
matlabbatch{1}.spm.spatial.preproc.warp.affreg  = 'mni';
matlabbatch{1}.spm.spatial.preproc.warp.fwhm    = 0;
matlabbatch{1}.spm.spatial.preproc.warp.samp    = 3;
matlabbatch{1}.spm.spatial.preproc.warp.write   = [0 1];   % [inverse forward]
spm_jobman('run', matlabbatch);

assert(exist(yField, 'file') == 2, 'Forward deformation field not written: %s', yField);
for k = 1:3
    ck = fullfile(t1dir, sprintf('c%d%s.nii', k, t1name));
    assert(exist(ck, 'file') == 2, 'Tissue map not written: %s', ck);
end
fprintf('[%s] Segmentation done: c1-c3 + %s\n', subLabel, yField);
end

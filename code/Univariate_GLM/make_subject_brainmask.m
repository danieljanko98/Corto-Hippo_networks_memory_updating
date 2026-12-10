function maskFile = make_subject_brainmask(bidsPath, subLabel, varargin)
% MAKE_SUBJECT_BRAINMASK  Anatomical brain mask on the subject's EPI grid.
%
% Builds an explicit analysis mask from SPM's tissue segmentations (c1 grey,
% c2 white, c3 CSF), resampled onto the functional grid. Intended to replace
% SPM's implicit masking in the first-level GLM.
%
% WHY
%   SPM's implicit mask keeps a voxel only if it exceeds mthresh x the global
%   mean in EVERY volume of EVERY run. Voxels whose signal sits near that
%   threshold — orbitofrontal and inferior temporal cortex especially, where
%   7T EPI signal is low — pass in most volumes and fail in a few, and a single
%   failure across ~1200 volumes removes them from the whole analysis. Lowering
%   the threshold trades that for admitting noise; it does not resolve it.
%
%   An anatomical mask decouples the analysis extent from per-volume intensity
%   fluctuation. Betas in low-signal voxels are noisy, but noisy is recoverable
%   and absent is not. It also makes the mask identical in construction across
%   subjects, which matters when the group analysis intersects them.
%
% Usage:
%   f = make_subject_brainmask('/data/projects/mega', 'sub-ez37')
%   f = make_subject_brainmask(bidsPath, sub, 'tpmThresh', 0.3, 'dilate', 2)
%
% Optional name-value pairs:
%   'tpmThresh'   : sum(c1+c2+c3) above this counts as brain   (default: 0.5)
%   'dilate'      : dilation in voxels after thresholding      (default: 1)
%   'includeCSF'  : include c3 in the sum                      (default: true)
%   'requireAll'  : error if any expected tissue map is
%                   missing, rather than quietly building from
%                   a partial set                              (default: true)
%   'funcPattern' : functional used to define the grid         (default: 'ra*_bold.nii')
%   'outFile'     : output path; '' = <prepDir>/brainmask_epi.nii
%   'overwrite'   : rebuild if it already exists               (default: false)
%
% Output:
%   maskFile — path to the written mask
%
% Daniel Janko, 2026

p = inputParser;
addRequired(p,  'bidsPath',    @(x) ischar(x)||isstring(x));
addRequired(p,  'subLabel',    @(x) ischar(x)||isstring(x));
addParameter(p, 'tpmThresh',   0.5,            @isnumeric);
addParameter(p, 'dilate',      1,              @isnumeric);
addParameter(p, 'includeCSF',  true,           @islogical);
addParameter(p, 'requireAll',  true,           @islogical);
addParameter(p, 'funcPattern', 'ra*_bold.nii', @ischar);
addParameter(p, 'outFile',     '',             @(x) ischar(x)||isstring(x));
addParameter(p, 'overwrite',   false,          @islogical);
parse(p, bidsPath, subLabel, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);
subLabel = char(opt.subLabel);
if ~startsWith(subLabel, 'sub-'); subLabel = ['sub-' subLabel]; end

if ~exist('spm', 'file'); error('SPM12 not found on the MATLAB path.'); end
spm('defaults', 'fmri');

prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
assert(exist(prepDir, 'dir') == 7, 'Preprocessing folder not found: %s', prepDir);

maskFile = char(opt.outFile);
if isempty(maskFile); maskFile = fullfile(prepDir, 'brainmask_epi.nii'); end

if exist(maskFile, 'file') && ~opt.overwrite
    fprintf('[%s] brain mask exists — reusing (%s)\n', subLabel, maskFile);
    return;
end

%% ── Reference grid: a functional image ───────────────────────────────────────
f = dir(fullfile(prepDir, opt.funcPattern));
assert(~isempty(f), 'No %s found in %s', opt.funcPattern, prepDir);
Vref = spm_vol(fullfile(f(1).folder, f(1).name));
Vref = Vref(1);

%% ── Tissue segments ──────────────────────────────────────────────────────────
tissues = {'c1', 'c2'};
if opt.includeCSF; tissues{end+1} = 'c3'; end

S = zeros(Vref.dim);
missing = {};
for t = 1:numel(tissues)
    h = dir(fullfile(prepDir, [tissues{t} '*.nii']));
    if isempty(h)
        missing{end+1} = tissues{t}; %#ok<AGROW>
        continue;
    end
    Vt = spm_vol(fullfile(h(1).folder, h(1).name));
    S  = S + resample_to(Vt, Vref);
end

% Build from a PARTIAL tissue set only if explicitly permitted. Otherwise a
% subject missing c3 would silently get a mask defined differently from every
% other subject, and the group analysis intersects those masks — an
% inconsistency that is invisible in the outputs and hard to trace later.
if ~isempty(missing)
    msg = sprintf(['[%s] Missing tissue segmentation(s): %s\n' ...
                   '  Looked in: %s\n' ...
                   '  Run segment_t1w(''%s'', bidsPath) for this subject.\n'], ...
                   subLabel, strjoin(missing, ', '), prepDir, ...
                   strrep(subLabel, 'sub-', ''));
    if opt.requireAll
        error(['%s  Every subject must use the same tissue set, or their masks ' ...
               'are not comparable.\n  Pass ''requireAll'', false to build from ' ...
               'what is present anyway.'], msg);
    else
        warning('%s  Building from the remaining tissues (''requireAll'' is false).', msg);
    end
end
assert(numel(missing) < numel(tissues), ...
    ['[%s] No tissue segmentations at all in %s.\n' ...
     'Run segment_t1w.m first — an explicit mask needs c1/c2/c3.'], subLabel, prepDir);

%% ── Threshold, clean up, and constrain to acquired signal ────────────────────
B = S > opt.tpmThresh;

if opt.dilate > 0
    B = dilate3(B, opt.dilate);
end

B = largest_component(B);   % drop stray specks outside the brain

% Voxels never acquired in any run cannot be analysed regardless of anatomy,
% so intersect with a permissive signal mask from the mean functional.
Yf = spm_read_vols(Vref);
g  = spm_global(Vref);
B  = B & (Yf > 0.05 * g);

nVox = sum(B(:));
assert(nVox > 1000, ...
    'Brain mask has only %d voxels — check tpmThresh and the segmentations.', nVox);

%% ── Write ────────────────────────────────────────────────────────────────────
Vo = Vref;
Vo.fname   = maskFile;
Vo.dt      = [spm_type('uint8') 0];
Vo.pinfo   = [1 0 0]';
Vo.descrip = sprintf('brain mask (tpm>%.2f, dilate %d) on EPI grid', ...
                     opt.tpmThresh, opt.dilate);
spm_write_vol(Vo, double(B));

fprintf('[%s] brain mask: %d voxels -> %s\n', subLabel, nVox, maskFile);

end   % make_subject_brainmask


%% =========================================================================
%  Helpers
%% =========================================================================

function Y = resample_to(Vsrc, Vref)
% Sample Vsrc on Vref's grid (trilinear), without writing an intermediate.
[x, y, z] = ndgrid(1:Vref.dim(1), 1:Vref.dim(2), 1:Vref.dim(3));
xyz = [x(:) y(:) z(:) ones(numel(x), 1)]';
M   = Vsrc.mat \ Vref.mat;
c   = M * xyz;
v   = spm_sample_vol(Vsrc, c(1,:), c(2,:), c(3,:), 1);
Y   = reshape(v, Vref.dim);
Y(isnan(Y)) = 0;
end


function B = dilate3(B, n)
% 6-neighbour binary dilation, n times. circshift so no toolbox is needed.
sh = {[1 0 0], [-1 0 0], [0 1 0], [0 -1 0], [0 0 1], [0 0 -1]};
for k = 1:n
    D = B;
    for s = 1:numel(sh)
        D = D | circshift(B, sh{s});
    end
    B = D;
end
end


function B = largest_component(B)
% Keep the largest connected component, using SPM's clustering so there is no
% Image Processing Toolbox dependency.
idx = find(B);
if isempty(idx); return; end
[i, j, k] = ind2sub(size(B), idx);
A = spm_clusters([i j k]');
if isempty(A); return; end
counts = accumarray(A(:), 1);
[~, big] = max(counts);
B = false(size(B));
B(idx(A == big)) = true;
end

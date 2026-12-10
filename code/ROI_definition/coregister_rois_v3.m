function coregister_rois_v3(subNum, bidsPath, varargin)
% COREGISTER_ROIS_V3  Subfield masks -> functional space, robust variant.
%
% Same two-stage logic as coregister_rois_v2.m, with three additions aimed at
% subjects where v2 leaves the masks misplaced. Each is independently
% switchable, so a subject can be run with only what it needs.
%
%   Stage 0a  SYNC MASK HEADERS TO THE T2   ('syncHeaders', default true)
%       For the case where the T2 registers correctly but the masks do not.
%       The transform found for the T2 is a world-space transform, and applying
%       it to a mask is only valid if SPM reads that mask as STARTING in the
%       T2's space. ITK-SNAP writes segmentations on the reference image's grid,
%       but its affine encoding does not always survive the round trip
%       identically — a sform/qform difference is enough. A viewer renders both
%       through their own headers and shows them aligned, while SPM sees two
%       different world footprints and displaces every mask by the same amount.
%       Where the voxel grids match, the masks are by definition on the T2's
%       grid, so copying the T2's orientation matrix onto them is exact.
%
%   Stage 0b  CENTRE-OF-MASS INITIALISATION  ('initCOM', default true)
%       SPM starts its search from the existing headers. A thin T2 slab and a
%       whole-brain T1 with distant origins can send the optimiser into a local
%       minimum, which is why identical settings succeed for most subjects and
%       fail for a few. The T2 (and the masks with it) is shifted so its
%       intensity-weighted centre of mass coincides with the target's. Only the
%       source moves; the target frame is untouched.
%
%   Stage 1/1b  REGISTER VIA THE NATIVE T1   ('via', default 'nativeT1')
%       v2 matches the T2 against the functional-resolution T1 (~3 mm). A
%       0.4 x 0.4 x 2 mm hippocampal slab has little to match against a volume
%       that blurred. This registers T2 -> native T1 instead, then composes with
%       a native T1 -> functional T1 transform, keeping both registrations
%       between images of comparable detail. 'via','funcT1' reverts to v2's
%       behaviour.
%
% Everything else is as v2: masks are copied to a working folder so rawdata is
% never mutated, reslicing is nearest-neighbour, and output is uint8 0/1.
%
% Usage:
%   coregister_rois_v3('kp81', '/data/projects/mega')
%   coregister_rois_v3('kp81', bidsPath, 'costFun', 'ncc')
%   coregister_rois_v3('kp81', bidsPath, 'via', 'funcT1')
%   coregister_rois_v3('kp81', bidsPath, 'syncHeaders', false, 'initCOM', false)
%
% Optional name-value pairs:
%   'via'         : 'nativeT1' | 'funcT1'                   (default: 'nativeT1')
%   'syncHeaders' : force mask .mat to the T2's where grids
%                   match, before transforming                    (default: true)
%   'initCOM'     : centre-of-mass initialisation                 (default: true)
%   'maxShift'    : largest centre-of-mass shift accepted, in mm.
%                   Beyond this the estimate is treated as unreliable and no
%                   shift is applied, since a wild shift pushes the masks out
%                   of the target FOV and every one comes back empty
%                                                                 (default: 60)
%   'costFun'     : 'nmi' | 'ncc' | 'ecc' | 'mi'                  (default: 'nmi')
%   'threshold'   : binarisation threshold                        (default: 0.5)
%   'roiPattern'  : which masks to take                     (default: '*_mask.nii')
%   'keepWork'    : keep the working folder                       (default: false)
%   'overwrite'   : redo even if outputs exist                    (default: true)
%
% Outputs:
%   derivatives/rois_coreg/<sub>/<name>_mask.nii   binary, functional grid
%   derivatives/rois_coreg_qc/<sub>/rT2_<sub>.nii  for visual checking
%   derivatives/rois_coreg/<sub>/coreg_report.txt  counts, volumes, settings
%
% Daniel Janko, 2026

%% ── Input handling ───────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'subNum');
addRequired(p,  'bidsPath',    @(x) ischar(x)||isstring(x));
addParameter(p, 'via',         'nativeT1',   @ischar);
addParameter(p, 'syncHeaders', true,         @islogical);
addParameter(p, 'initCOM',     true,         @islogical);
addParameter(p, 'maxShift',    60,           @isnumeric);
addParameter(p, 'costFun',     'nmi',        @ischar);
addParameter(p, 'threshold',   0.5,          @isnumeric);
addParameter(p, 'roiPattern',  '*_mask.nii', @ischar);
addParameter(p, 'keepWork',    false,        @islogical);
addParameter(p, 'overwrite',   true,         @islogical);
% Folder holding the binary subfield masks drawn on the T2w (output of
% extract_subfields.m). SUB is replaced by the subject label. Default
% derivatives/subfield_masks/<sub>.
addParameter(p, 'roiDir',      '',           @(x) ischar(x)||isstring(x));
parse(p, subNum, bidsPath, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);

if isnumeric(opt.subNum)
    subLabel = sprintf('sub-%02d', opt.subNum);
else
    s = char(opt.subNum);
    if startsWith(s, 'sub-'); subLabel = s; else; subLabel = ['sub-' s]; end
end

if ~exist('spm', 'file'); error('SPM12 not found on the MATLAB path.'); end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

%% ── Paths ────────────────────────────────────────────────────────────────────
anatDir = fullfile(bidsPath, 'rawdata', subLabel, 'anat');
roiDir  = char(opt.roiDir);
if isempty(roiDir)
    roiDir = fullfile(bidsPath, 'derivatives', 'subfield_masks', subLabel);
else
    roiDir = strrep(roiDir, 'SUB', subLabel);
end
% The coregistered T2 used for visual checking goes to a separate folder, so
% rois_coreg/<sub>/ holds nothing but masks (every script globs *.nii there).
qcDir   = fullfile(bidsPath, 'derivatives', 'rois_coreg_qc', subLabel);
prepDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
outDir  = fullfile(bidsPath, 'derivatives', 'rois_coreg', subLabel);
workDir = fullfile(bidsPath, 'derivatives', 'rois_coreg', subLabel, '_work');

fprintf('\n=== coregister_rois_v3: %s ===\n', subLabel);

if exist(outDir, 'dir') && ~opt.overwrite
    if ~isempty(dir(fullfile(outDir, '*.nii')))
        fprintf('Outputs already exist and overwrite is false — nothing to do.\n');
        return;
    end
end
if ~exist(outDir,  'dir'); mkdir(outDir);  end
% Earlier versions left the QC image next to the masks, where *.nii globs
% picked it up as an ROI. Remove any such leftover.
staleQC = dir(fullfile(outDir, 'rT2_*.nii'));
for k = 1:numel(staleQC); delete(fullfile(staleQC(k).folder, staleQC(k).name)); end
if exist(workDir, 'dir');  rmdir(workDir, 's'); end
mkdir(workDir);

% Final output grid: the functional-resolution T1
t1Hits = dir(fullfile(prepDir, ['r' subLabel '_T1w.nii']));
if isempty(t1Hits); t1Hits = dir(fullfile(prepDir, 'r*_T1w.nii')); end
assert(~isempty(t1Hits), ...
    ['Coregistered T1 (r%s_T1w.nii) not found in %s.\n' ...
     'Run coregister_to_meanfunc.m first.'], subLabel, prepDir);
t1File = fullfile(t1Hits(1).folder, t1Hits(1).name);

% Registration target
useNative = strcmpi(opt.via, 'nativeT1');
nativeT1  = '';
if useNative
    nHits = dir(fullfile(anatDir, [subLabel '_T1w.nii']));
    if isempty(nHits); nHits = dir(fullfile(prepDir, [subLabel '_T1w.nii'])); end
    if isempty(nHits)
        warning(['Native T1 not found — falling back to the functional-resolution ' ...
                 'T1. That is the harder registration.']);
        useNative = false;
    else
        nativeT1 = fullfile(nHits(1).folder, nHits(1).name);
    end
end
regTarget = t1File;
if useNative; regTarget = nativeT1; end

t2Hits = dir(fullfile(anatDir, [subLabel '_T2w.nii']));
assert(~isempty(t2Hits), 'T2w not found: %s', fullfile(anatDir, [subLabel '_T2w.nii']));
t2File = fullfile(t2Hits(1).folder, t2Hits(1).name);

roiHits = dir(fullfile(roiDir, opt.roiPattern));
roiHits = roiHits(~startsWith({roiHits.name}, 'r'));
assert(~isempty(roiHits), 'No masks matching %s in %s', opt.roiPattern, roiDir);

fprintf('Output grid  : %s\n', t1File);
fprintf('Reg target   : %s  (%s)\n', regTarget, ...
    tern(useNative, 'native resolution', 'functional resolution'));
fprintf('T2           : %s\n', t2File);
fprintf('Masks        : %d | costFun %s | syncHeaders %d | initCOM %d\n\n', ...
    numel(roiHits), opt.costFun, opt.syncHeaders, opt.initCOM);

%% ── Copy into the working folder ─────────────────────────────────────────────
t2Work = fullfile(workDir, ['T2_' subLabel '.nii']);
copyfile(t2File, t2Work);

maskWork = cell(numel(roiHits), 1);
for k = 1:numel(roiHits)
    maskWork{k} = fullfile(workDir, roiHits(k).name);
    copyfile(fullfile(roiHits(k).folder, roiHits(k).name), maskWork{k});
end
fprintf('Copied T2 and %d mask(s) to the working folder.\n', numel(maskWork));

%% ── Stage 0a: put the masks in exactly the T2's space ────────────────────────
V2o = spm_vol(t2File);  V2o = V2o(1);

nSynced = 0;  offsets = [];
for k = 1:numel(maskWork)
    Vm = spm_vol(maskWork{k});  Vm = Vm(1);

    if ~isequal(Vm.dim, V2o.dim)
        warning(['%s has a different grid from the T2 (%s vs %s) — cannot sync ' ...
                 'its header safely. If this mask misplaces, that is why.'], ...
                 roiHits(k).name, mat2str(Vm.dim), mat2str(V2o.dim));
        continue;
    end

    d = max_corner_offset(Vm, V2o);
    offsets(end+1) = d; %#ok<AGROW>

    if opt.syncHeaders && d > 1e-3
        spm_get_space(maskWork{k}, V2o.mat);
        nSynced = nSynced + 1;
    end
end

if ~isempty(offsets)
    fprintf('Mask vs T2 world-space offset: max %.2f mm\n', max(offsets));
end
if nSynced > 0
    fprintf(['Stage 0a: %d mask header(s) did NOT match the T2 and were synced.\n' ...
             '          This is the usual cause of masks failing while the T2 ' ...
             'succeeds.\n'], nSynced);
elseif ~isempty(offsets) && max(offsets) <= 1e-3
    fprintf('Stage 0a: mask headers already match the T2 — nothing to sync.\n');
end

%% ── Stage 0b: centre-of-mass initialisation ──────────────────────────────────
if opt.initCOM
    shift = com_offset(t2Work, regTarget);

    % A centre-of-mass estimate can be thrown off by a bias field, an inverted
    % contrast, or a mostly-background image. Applying a wild shift pushes the
    % masks out of the target FOV, and every one comes back empty after
    % reslicing. Refuse rather than proceed.
    if norm(shift) > opt.maxShift
        warning(['Centre-of-mass shift of %.0f mm exceeds maxShift (%.0f mm) — ' ...
                 'NOT applied.\n  The COM estimate is unreliable for this ' ...
                 'subject, most likely because of a bias field or an unusual ' ...
                 'field of view.\n  Registration will start from the existing ' ...
                 'headers instead.'], norm(shift), opt.maxShift);
        shift = [0 0 0];
    end

    if any(abs(shift) > 1e-6)
        Msh = eye(4); Msh(1:3,4) = shift;
        spm_get_space(t2Work, Msh * spm_get_space(t2Work));
        for k = 1:numel(maskWork)
            spm_get_space(maskWork{k}, Msh * spm_get_space(maskWork{k}));
        end
        fprintf('Stage 0b: centre-of-mass shift [%.1f %.1f %.1f] mm\n', shift);
    end
end

% Starting orientation AFTER stages 0a/0b, so the transform recovered below is
% exactly what the registration itself contributed.
M_before = spm_get_space(t2Work);

%% ── Stage 1: T2 -> registration target ───────────────────────────────────────
fprintf('\nStage 1: coregistering T2 to %s (%s)...\n', ...
    tern(useNative, 'native T1', 'functional-resolution T1'), opt.costFun);

job = {};
job{1}.spm.spatial.coreg.estwrite.ref    = {[regTarget ',1']};
job{1}.spm.spatial.coreg.estwrite.source = {[t2Work ',1']};
job{1}.spm.spatial.coreg.estwrite.other  = {''};
job{1}.spm.spatial.coreg.estwrite.eoptions.cost_fun = opt.costFun;
job{1}.spm.spatial.coreg.estwrite.eoptions.sep      = [4 2];
job{1}.spm.spatial.coreg.estwrite.eoptions.tol      = ...
    [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
job{1}.spm.spatial.coreg.estwrite.eoptions.fwhm     = [7 7];
job{1}.spm.spatial.coreg.estwrite.roptions.interp   = 4;
job{1}.spm.spatial.coreg.estwrite.roptions.wrap     = [0 0 0];
job{1}.spm.spatial.coreg.estwrite.roptions.mask     = 0;
job{1}.spm.spatial.coreg.estwrite.roptions.prefix   = 'r';

spm_jobman('run', job);

[wd, wn, we] = fileparts(t2Work);
rT2 = fullfile(wd, ['r' wn we]);
assert(exist(rT2, 'file') == 2, 'Stage 1 produced no resliced T2 (%s)', rT2);

M_T2 = spm_get_space(t2Work) / M_before;
fprintf('  Translation found: [%.1f %.1f %.1f] mm\n', M_T2(1:3,4));

%% ── Stage 1b: native T1 -> functional T1 ─────────────────────────────────────
M_T1 = eye(4);
if useNative
    fprintf('\nStage 1b: native T1 -> functional-resolution T1...\n');

    t1Work = fullfile(workDir, ['T1native_' subLabel '.nii']);
    copyfile(nativeT1, t1Work);
    M_t1_before = spm_get_space(t1Work);

    job = {};
    job{1}.spm.spatial.coreg.estimate.ref    = {[t1File ',1']};
    job{1}.spm.spatial.coreg.estimate.source = {[t1Work ',1']};
    job{1}.spm.spatial.coreg.estimate.other  = {''};
    job{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
    job{1}.spm.spatial.coreg.estimate.eoptions.sep      = [4 2];
    job{1}.spm.spatial.coreg.estimate.eoptions.tol      = ...
        [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
    job{1}.spm.spatial.coreg.estimate.eoptions.fwhm     = [7 7];
    spm_jobman('run', job);

    M_T1 = spm_get_space(t1Work) / M_t1_before;
    fprintf('  Translation found: [%.1f %.1f %.1f] mm\n', M_T1(1:3,4));
end

%% ── Stage 2: compose and apply to the masks ──────────────────────────────────
% Order matters: the T2 transform first, then the T1 transform.
fprintf('\nStage 2: applying the composed transform to the masks...\n');

M_rel = M_T1 * M_T2;
for k = 1:numel(maskWork)
    spm_get_space(maskWork{k}, M_rel * spm_get_space(maskWork{k}));
end
fprintf('  Applied to %d mask(s).\n', numel(maskWork));

%% ── Stage 2b: do the masks still fall inside the target? ─────────────────────
% If a stage diverged, the masks land outside the T1's field of view and stage
% 3 returns an entirely empty volume for every one of them. Catching it here
% means an actionable error rather than a folder of empty masks that only shows
% up much later.
Vt1chk = spm_vol(t1File);  Vt1chk = Vt1chk(1);
fracIn = nan(numel(maskWork), 1);

for k = 1:numel(maskWork)
    Vm = spm_vol(maskWork{k});  Vm = Vm(1);
    Ym = spm_read_vols(Vm);
    idx = find(Ym > opt.threshold);
    if isempty(idx); fracIn(k) = 0; continue; end

    [i, j, l] = ind2sub(Vm.dim, idx);
    world = Vm.mat * [i(:)'; j(:)'; l(:)'; ones(1, numel(idx))];
    vox   = Vt1chk.mat \ world;

    inFOV = vox(1,:) >= 0.5 & vox(1,:) <= Vt1chk.dim(1)+0.5 & ...
            vox(2,:) >= 0.5 & vox(2,:) <= Vt1chk.dim(2)+0.5 & ...
            vox(3,:) >= 0.5 & vox(3,:) <= Vt1chk.dim(3)+0.5;
    fracIn(k) = mean(inFOV);
end

fprintf('  Mask voxels falling inside the target FOV: %.0f%% (min %.0f%%)\n', ...
    100*mean(fracIn, 'omitnan'), 100*min(fracIn));

if max(fracIn) < 0.01
    error(['Every mask lands OUTSIDE the target field of view — reslicing ' ...
           'would produce empty masks for this subject.\n\n' ...
           'Transforms applied:\n' ...
           '  stage 1  (T2 -> %s) translation [%.1f %.1f %.1f] mm\n' ...
           '  stage 1b (native T1 -> func T1) translation [%.1f %.1f %.1f] mm\n\n' ...
           'A translation in the hundreds means that stage diverged. Try, in order:\n' ...
           '  ''costFun'', ''ncc''\n' ...
           '  ''initCOM'', false      (if the COM shift is large)\n' ...
           '  ''via'', ''funcT1''       (if stage 1b is the one that diverged)\n' ...
           '  reorient the T2 by hand in SPM Display, then re-run\n\n' ...
           'Nothing has been written — the previous output is untouched.'], ...
           tern(useNative,'native T1','func T1'), M_T2(1,4), M_T2(2,4), M_T2(3,4), ...
           M_T1(1,4), M_T1(2,4), M_T1(3,4));
elseif min(fracIn) < 0.5
    warning(['At least one mask is more than half outside the target FOV ' ...
             '(min %.0f%%). Check the output carefully.'], 100*min(fracIn));
end

%% ── Stage 3: reslice onto the functional grid ────────────────────────────────
fprintf('\nStage 3: reslicing masks to the functional grid (nearest neighbour)...\n');

resliceScans = [{[t1File ',1']}; cellfun(@(f) [f ',1'], maskWork, 'UniformOutput', false)];

job = {};
job{1}.spm.spatial.realign.write.data           = resliceScans;
job{1}.spm.spatial.realign.write.roptions.which = [1 0];
job{1}.spm.spatial.realign.write.roptions.interp= 0;
job{1}.spm.spatial.realign.write.roptions.wrap  = [0 0 0];
job{1}.spm.spatial.realign.write.roptions.mask  = 0;
job{1}.spm.spatial.realign.write.roptions.prefix= 'r';

spm_jobman('run', job);

%% ── Stage 4: binarise and write ──────────────────────────────────────────────
fprintf('\nStage 4: binarising and writing output...\n');

Vt1   = spm_vol(t1File);
voxT1 = abs(det(Vt1(1).mat(1:3,1:3)));

reportLines = {};
reportLines{end+1} = sprintf('coregister_rois_v3  %s  %s', subLabel, datestr(now));
reportLines{end+1} = sprintf('via %s | costFun %s | syncHeaders %d | initCOM %d | thr %g', ...
    opt.via, opt.costFun, opt.syncHeaders, opt.initCOM, opt.threshold);
reportLines{end+1} = sprintf('masks synced to T2: %d | max mask-T2 offset: %.2f mm', ...
    nSynced, max([offsets 0]));
reportLines{end+1} = sprintf('%-28s %10s %12s %10s %12s', ...
    'mask', 'orig_vox', 'orig_mm3', 'out_vox', 'out_mm3');

for k = 1:numel(maskWork)
    [wd2, wn2, we2] = fileparts(maskWork{k});
    rMask = fullfile(wd2, ['r' wn2 we2]);
    if ~exist(rMask, 'file')
        warning('No resliced output for %s — skipped.', roiHits(k).name);
        continue;
    end

    Vo = spm_vol(fullfile(roiHits(k).folder, roiHits(k).name));
    Yo = spm_read_vols(Vo(1));
    nOrig  = sum(Yo(:) > opt.threshold);
    mmOrig = nOrig * abs(det(Vo(1).mat(1:3,1:3)));

    V = spm_vol(rMask);
    Y = spm_read_vols(V(1));
    Y(isnan(Y)) = 0;
    B = Y > opt.threshold;

    nOut  = sum(B(:));
    mmOut = nOut * voxT1;

    Vout = V(1);
    Vout.fname   = fullfile(outDir, roiHits(k).name);
    Vout.dt      = [spm_type('uint8') 0];
    Vout.pinfo   = [1 0 0]';
    Vout.descrip = sprintf('%s coreg v3 (nn, thr %g)', subLabel, opt.threshold);
    spm_write_vol(Vout, double(B));

    pctChange = 100 * (mmOut - mmOrig) / max(mmOrig, eps);
    flag = '';
    if nOut == 0
        flag = '   <- EMPTY';
    elseif abs(pctChange) > 25
        flag = sprintf('   <- volume changed %+.0f%%', pctChange);
    end

    fprintf('  %-26s %6d vox -> %6d vox  (%.0f -> %.0f mm3)%s\n', ...
        roiHits(k).name, nOrig, nOut, mmOrig, mmOut, flag);

    reportLines{end+1} = sprintf('%-28s %10d %12.0f %10d %12.0f', ...
        roiHits(k).name, nOrig, mmOrig, nOut, mmOut); %#ok<AGROW>
end

if ~exist(qcDir, 'dir'); mkdir(qcDir); end
copyfile(rT2, fullfile(qcDir, ['rT2_' subLabel '.nii']));

fid = fopen(fullfile(outDir, 'coreg_report.txt'), 'w');
fprintf(fid, '%s\n', reportLines{:});
fclose(fid);

if ~opt.keepWork
    rmdir(workDir, 's');
else
    fprintf('\nWorking folder kept: %s\n', workDir);
end

fprintf('\nDone. Output: %s\n', outDir);
fprintf(['\nCheck before trusting it:\n' ...
         '  spm_check_registration(''%s'', ...\n' ...
         '                         ''%s'')\n' ...
         'On the native route the coregistered T2 sits in NATIVE T1 space, so\n' ...
         'check it against that image, not the functional one.\n'], ...
         regTarget, fullfile(qcDir, ['rT2_' subLabel '.nii']));

fprintf(['\nIf a subject still fails, in order:\n' ...
         '  1. ''costFun'', ''ncc''     copes better than nmi with a thin slab\n' ...
         '  2. ''via'', ''funcT1''      if the native T1 is poor quality\n' ...
         '  3. ''initCOM'', false      if the COM shift is misled by the FOV\n' ...
         '  4. Reorient the T2 by hand in SPM Display (origin near AC), save,\n' ...
         '     then re-run. Nothing beats a good starting estimate.\n']);

end


%% =========================================================================
%  Helpers
%% =========================================================================

function d = max_corner_offset(Va, Vb)
% Largest distance in mm between corresponding grid corners of two volumes.
% Zero means they occupy the same physical space, whatever their headers
% encode — which is the question that matters, not whether the matrices are
% written identically.
dim = Va.dim;
c = [1 1 1; dim(1) 1 1; 1 dim(2) 1; 1 1 dim(3); ...
     dim(1) dim(2) 1; dim(1) 1 dim(3); 1 dim(2) dim(3); dim]';
c = [c; ones(1, size(c,2))];
wa = Va.mat * c;
wb = Vb.mat * c;
d  = max(sqrt(sum((wa(1:3,:) - wb(1:3,:)).^2, 1)));
end


function shift = com_offset(srcFile, refFile)
% Translation moving the source's centre of mass onto the reference's, in mm.
% Intensity-weighted over supra-threshold voxels, so it tolerates the two
% images covering very different fields of view.
shift = [0 0 0];
try
    cSrc = centre_of_mass(srcFile);
    cRef = centre_of_mass(refFile);
    if any(isnan([cSrc cRef])); return; end
    shift = cRef - cSrc;
catch
    % Leave at zero if either image cannot be read
end
end


function c = centre_of_mass(f)
V = spm_vol(f);
Y = spm_read_vols(V(1));
Y(isnan(Y)) = 0;
Y = Y - min(Y(:));
thr = 0.2 * max(Y(:));
M = Y > thr;
if ~any(M(:)); c = [NaN NaN NaN]; return; end

idx = find(M);
w   = Y(idx);
[i, j, k] = ind2sub(size(Y), idx);
vox = [sum(i.*w) sum(j.*w) sum(k.*w)] / sum(w);
mm  = V(1).mat * [vox(:); 1];
c   = mm(1:3)';
end


function out = tern(c, a, b)
if c; out = a; else; out = b; end
end

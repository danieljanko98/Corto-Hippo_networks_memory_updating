function make_intersection_mask(folderA, folderB, subjectsDir, outputDir, bidsPath , varargin)
% MAKE_INTERSECTION_MASK  Intersect two MNI masks and warp to each subject's native space.
%
%   make_intersection_mask(folderA, folderB, subjectsDir, outputDir)
%   make_intersection_mask(..., 'Name', Value, ...)
%
% INPUTS
%   folderA      : full path to folder containing mask A (.nii, MNI space)
%   folderB      : full path to folder containing mask B (.nii, MNI space)
%   subjectsDir  : parent directory containing one subdirectory per subject
%   outputDir    : where to write the MNI intersection mask
%
% OPTIONAL NAME-VALUE PAIRS
%   'maskApattern'  : glob used to find mask A in folderA   (default '*.nii')
%   'maskBpattern'  : glob used to find mask B in folderB   (default '*.nii')
%   'subjectPattern': glob for subject folders              (default 'sub-*')
%   'deformGlob'    : glob for the forward deformation field (default 'y_*.nii')
%                     SPM Segment produces y_*.nii = native->MNI (forward).
%                     The inverse is applied programmatically for MNI->native warping,
%                     with the meanfunc as the output grid reference (same as
%                     create_peak_masks.m). No separate iy_*.nii file needed.
%   'deformSubdir'  : subfolder within each subject dir to look for y_*.nii
%                     (default '' = subject root). Example: 'anat'.
%   'meanfuncName'  : filename glob of the reference EPI image in native space
%                     (default '*_meanfunc.nii'). Defines the output voxel grid.
%   'meanfuncSubdir': subfolder within each subject dir that holds meanfunc
%                     (default '' = subject root). Example: 'func'.
%   'outPrefix'     : output filename prefix (default 'intersection')
%
% OUTPUTS (written to disk)
%   <outputDir>/<outPrefix>_MNI.nii                       - intersection in MNI space
%   <subject>/<outPrefix>_native.nii                      - intersection in each
%                                                           subject's native (meanfunc) space
%
% DEPENDENCIES
%   SPM12 (or SPM25) on the MATLAB path.
%
% NOTES
%   * Masks are treated as binary: intersection = (i1>0) & (i2>0).
%   * Nearest-neighbour interpolation is used everywhere to keep values binary.
%   * If maskA and maskB have different voxel grids, spm_imcalc will resample
%     mask B onto mask A's grid before computing the intersection.
%
% Daniel Janko, 2026

% -------------------------------------------------------------------------
% Parse options
% -------------------------------------------------------------------------
p = inputParser;
addParameter(p, 'maskApattern',   '*.nii');
addParameter(p, 'maskBpattern',   '*.nii');
addParameter(p, 'subjectPattern', 'sub-*');
addParameter(p, 'deformGlob',     'y_*.nii');
addParameter(p, 'deformSubdir',   '');
addParameter(p, 'meanfuncName',   '*meanfunc.nii');
addParameter(p, 'meanfuncSubdir', '');
addParameter(p, 'outPrefix',      'intersection');
addParameter(p, 'minVoxels',      20);
% Native output goes to derivatives/masks/native/<sub>/<outSubdir>/
addParameter(p, 'outSubdir',      'clusters');
% Participants to warp for. Empty = every participant in
% rawdata/participants.tsv (subjectsDir/subjectPattern are then ignored).
addParameter(p, 'subjects',       {});
parse(p, varargin{:});
opt = p.Results;

% -------------------------------------------------------------------------
% Sanity checks & SPM init
% -------------------------------------------------------------------------
assert(exist('spm','file')==2, 'SPM not found on the MATLAB path.');
if ~exist(outputDir,'dir'); mkdir(outputDir); end
spm('defaults','FMRI');
spm_jobman('initcfg');

% -------------------------------------------------------------------------
% Locate input masks
% -------------------------------------------------------------------------
aList = dir(fullfile(folderA, opt.maskApattern));
bList = dir(fullfile(folderB, opt.maskBpattern));
assert(~isempty(aList), 'No mask found in %s matching %s', folderA, opt.maskApattern);
assert(~isempty(bList), 'No mask found in %s matching %s', folderB, opt.maskBpattern);
if numel(aList) > 1
    warning('Multiple files match %s in %s; using the first: %s', ...
        opt.maskApattern, folderA, aList(1).name);
end
if numel(bList) > 1
    warning('Multiple files match %s in %s; using the first: %s', ...
        opt.maskBpattern, folderB, bList(1).name);
end
maskA = fullfile(aList(1).folder, aList(1).name);
maskB = fullfile(bList(1).folder, bList(1).name);

fprintf('Mask A : %s\n', maskA);
fprintf('Mask B : %s\n', maskB);

% -------------------------------------------------------------------------
% 1) Intersection in MNI space (spm_imcalc)
% -------------------------------------------------------------------------
mniOut = fullfile(outputDir, sprintf('%s_MNI.nii', opt.outPrefix));

clear matlabbatch
matlabbatch{1}.spm.util.imcalc.input          = {[maskA ',1']; [maskB ',1']};
matlabbatch{1}.spm.util.imcalc.output         = sprintf('%s_MNI.nii', opt.outPrefix);
matlabbatch{1}.spm.util.imcalc.outdir         = {outputDir};
matlabbatch{1}.spm.util.imcalc.expression     = '(i1>0) & (i2>0)';
matlabbatch{1}.spm.util.imcalc.var            = struct('name', {}, 'value', {});
matlabbatch{1}.spm.util.imcalc.options.dmtx   = 0;
matlabbatch{1}.spm.util.imcalc.options.mask   = 0;
matlabbatch{1}.spm.util.imcalc.options.interp = 0;   % nearest neighbour
matlabbatch{1}.spm.util.imcalc.options.dtype  = spm_type('uint8');
spm_jobman('run', matlabbatch);

fprintf('\nMNI intersection written: %s\n', mniOut);

% Quick sanity: warn if intersection is empty
V = spm_vol(mniOut);
X = spm_read_vols(V);
nVox = nnz(X);
if nVox == 0
    warning('Intersection mask is EMPTY. Check that the two masks overlap and are in the same MNI template.');
    return
else
    fprintf('Intersection volume: %d voxels.\n', nVox);
end

% -------------------------------------------------------------------------
% 2) Label individual clusters and write one NIfTI per cluster (MNI space)
% -------------------------------------------------------------------------
[L, nClusters] = spm_bwlabel(double(X > 0), 26);   % 26-connectivity
fprintf('Clusters found: %d (minimum size threshold: %d voxels)\n', nClusters, opt.minVoxels);

% Voxel volume in mm3, from the determinant of the voxel-to-world transform
voxVol_mm3 = abs(det(V.mat(1:3, 1:3)));

clusterFiles = {};
cIdx = 0;
rep  = struct('cluster', {}, 'nVox', {}, 'vol_mm3', {}, ...
              'cog_x', {}, 'cog_y', {}, 'cog_z', {}, 'cog_inside', {}, ...
              'rep_x', {}, 'rep_y', {}, 'rep_z', {}, ...
              'ext_x_mm', {}, 'ext_y_mm', {}, 'ext_z_mm', {}, 'file', {});

for c = 1:nClusters
    Yc   = uint8(L == c);
    nVox = nnz(Yc);
    if nVox < opt.minVoxels
        fprintf('  Cluster %02d: %d voxels — below threshold, skipping.\n', c, nVox);
        continue
    end
    cIdx  = cIdx + 1;
    cName = sprintf('%s_cluster%02d_MNI.nii', opt.outPrefix, cIdx);
    cFile = fullfile(outputDir, cName);
    Vc        = V;
    Vc.fname  = cFile;
    Vc.dt     = [spm_type('uint8') 0];
    Vc.pinfo  = [1; 0; 352];
    Vc.descrip = sprintf('Intersection cluster %d (%d vox)', cIdx, nVox);
    spm_write_vol(Vc, double(Yc));
    clusterFiles{end+1} = cFile; %#ok<AGROW>

    % ── Coordinates ──────────────────────────────────────────────────────
    % An intersection mask carries no statistic, so there is no peak voxel to
    % report. The centre of gravity is the appropriate descriptor. For a
    % concave or C-shaped cluster the centre of gravity can fall OUTSIDE the
    % cluster, so the nearest in-mask voxel is reported alongside it and a
    % flag records whether the centre of gravity itself is inside.
    [vi, vj, vk] = ind2sub(size(Yc), find(Yc));
    cogVox = [mean(vi), mean(vj), mean(vk)];
    cogMNI = V.mat * [cogVox(:); 1];
    cogMNI = cogMNI(1:3)';

    nearestVox = round(cogVox);
    inside = nearestVox(1) >= 1 && nearestVox(2) >= 1 && nearestVox(3) >= 1 && ...
             all(nearestVox <= size(Yc)) && Yc(nearestVox(1), nearestVox(2), nearestVox(3)) > 0;
    if inside
        repVox = nearestVox;
    else
        d = (vi - cogVox(1)).^2 + (vj - cogVox(2)).^2 + (vk - cogVox(3)).^2;
        [~, mi] = min(d);
        repVox  = [vi(mi), vj(mi), vk(mi)];
    end
    repMNI = V.mat * [repVox(:); 1];
    repMNI = repMNI(1:3)';

    % Bounding-box extent in mm, along each image axis
    ext = ([max(vi)-min(vi), max(vj)-min(vj), max(vk)-min(vk)] + 1) .* ...
          sqrt(sum(V.mat(1:3,1:3).^2, 1));

    rep(end+1) = struct('cluster', cIdx, 'nVox', nVox, ...
        'vol_mm3', nVox * voxVol_mm3, ...
        'cog_x', cogMNI(1), 'cog_y', cogMNI(2), 'cog_z', cogMNI(3), ...
        'cog_inside', inside, ...
        'rep_x', repMNI(1), 'rep_y', repMNI(2), 'rep_z', repMNI(3), ...
        'ext_x_mm', ext(1), 'ext_y_mm', ext(2), 'ext_z_mm', ext(3), ...
        'file', cName); %#ok<AGROW>

    fprintf('  Cluster %02d: %5d voxels (%7.1f mm3)  COG [%6.1f %6.1f %6.1f]%s → %s\n', ...
        cIdx, nVox, nVox*voxVol_mm3, cogMNI(1), cogMNI(2), cogMNI(3), ...
        tern(inside, '', ' *outside*'), cName);
end
fprintf('%d cluster(s) passed the %d-voxel threshold.\n', numel(clusterFiles), opt.minVoxels);

% ── Write the coordinate table ───────────────────────────────────────────
if ~isempty(rep)
    Trep = struct2table(rep);
    Trep = movevars(Trep, 'file', 'After', size(Trep, 2) - 1);
    csvFile = fullfile(outputDir, sprintf('%s_cluster_coordinates.csv', opt.outPrefix));
    writetable(Trep, csvFile);
    fprintf('Cluster coordinates written: %s\n', csvFile);

    xlsFile = fullfile(outputDir, sprintf('%s_cluster_coordinates.xlsx', opt.outPrefix));
    if exist(xlsFile, 'file'); delete(xlsFile); end
    writetable(Trep, xlsFile, 'Sheet', 'Clusters');
    writecell({ ...
     'Script',        [mfilename('fullpath') '.m']; ...
     'Run date',      char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')); ...
     'Mask A',        maskA; ...
     'Mask B',        maskB; ...
     'Space',         'MNI, coordinates in mm'; ...
     'Connectivity',  '26-neighbour (spm_bwlabel)'; ...
     'Min cluster',   opt.minVoxels; ...
     'Voxel volume',  sprintf('%.3f mm3', voxVol_mm3); ...
     'cog_*',         'Centre of gravity of the cluster, in MNI mm'; ...
     'cog_inside',    'Whether the centre of gravity falls within the cluster itself'; ...
     'rep_*',         'Nearest in-mask voxel to the centre of gravity; equals cog when cog_inside is true'; ...
     'ext_*_mm',      'Bounding-box extent along each image axis'; ...
     'NOTE',          'An intersection mask carries no statistic, so no peak voxel or peak intensity can be reported'; ...
     }, xlsFile, 'Sheet', 'Metadata');
    fprintf('Cluster coordinates written: %s\n', xlsFile);
end
if isempty(clusterFiles)
    warning('No clusters survived the minimum voxel threshold. Exiting.');
    return
end

% -------------------------------------------------------------------------
% 3) Per-subject: warp each cluster mask MNI -> native -> reslice to meanfunc
% -------------------------------------------------------------------------
if ~isempty(opt.subjects)
    subNames = regexprep(cellstr(opt.subjects), '^(?!sub-)', 'sub-');
else
    subNames = {};
    try
        subNames = mega_subjects(bidsPath);
    catch
    end
end
if ~isempty(subNames)
    subs = struct('name', subNames(:)');
else
    subs = dir(fullfile(subjectsDir, opt.subjectPattern));
    subs = subs([subs.isdir]);
end
assert(~isempty(subs), 'No subjects found (participants.tsv or %s/%s).', ...
    subjectsDir, opt.subjectPattern);
warpedSubs = {}; skippedSubs = {}; skippedWhy = {};

fprintf('\nFound %d subjects. Starting warp loop...\n', numel(subs));

for s = 1:numel(subs)
    subjName   = subs(s).name;
    subjDir    = fullfile(bidsPath, 'derivatives', 'preprocessing', subjName);
    subjDirOut = fullfile(bidsPath, 'derivatives', 'masks', 'native', subjName, opt.outSubdir);
    if ~exist(subjDirOut,'dir'); mkdir(subjDirOut); end

    fprintf('\n=== %s ===\n', subjName);

    % --- locate deformation field ---
    defDir  = fullfile(subjDir, opt.deformSubdir);
    defHits = dir(fullfile(defDir, opt.deformGlob));
    if isempty(defHits)
        warning('  No %s in %s. Skipping.', opt.deformGlob, defDir);
        skippedSubs{end+1} = subjName; skippedWhy{end+1} = ['no deformation field ' opt.deformGlob]; %#ok<AGROW>
        continue
    end
    iyFile = fullfile(defHits(1).folder, defHits(1).name);

    % --- locate meanfunc ---
    mfDir    = fullfile(subjDir, opt.meanfuncSubdir);
    funcName = [subs(s).name, '_meanfunc.nii'];
    mfFile   = fullfile(mfDir, funcName);
    if ~exist(mfFile,'file')
        warning('  %s not found. Skipping.', mfFile);
        skippedSubs{end+1} = subjName; skippedWhy{end+1} = 'no mean functional'; %#ok<AGROW>
        continue
    end

    % --- Warp each cluster mask to native space ---
    wPrefix = 'w';
    for c = 1:numel(clusterFiles)
        cFile    = clusterFiles{c};
        [cDir, cBase, cExt] = fileparts(cFile);
        finalMask = fullfile(subjDirOut, ...
            sprintf('%s_cluster%02d_native.nii', opt.outPrefix, c));

        clear matlabbatch
        matlabbatch{1}.spm.util.defs.comp{1}.inv.comp{1}.def    = {iyFile};
        matlabbatch{1}.spm.util.defs.comp{1}.inv.space           = {mfFile};
        matlabbatch{1}.spm.util.defs.out{1}.pull.fnames          = {cFile};
        matlabbatch{1}.spm.util.defs.out{1}.pull.savedir.saveusr = {subjDirOut};
        matlabbatch{1}.spm.util.defs.out{1}.pull.interp          = 0;
        matlabbatch{1}.spm.util.defs.out{1}.pull.mask            = 0;
        matlabbatch{1}.spm.util.defs.out{1}.pull.fwhm            = [0 0 0];
        matlabbatch{1}.spm.util.defs.out{1}.pull.prefix          = 'w';
        spm_jobman('run', matlabbatch);

        % SPM writes w<filename>.nii next to the source file in outputDir
        candidates = { ...
            fullfile(subjDirOut, ['w' cBase cExt]), ...
            fullfile(cDir,       ['w' cBase cExt]) };
        warpedOut = '';
        for ci = 1:numel(candidates)
            if exist(candidates{ci},'file')
                warpedOut = candidates{ci};
                break
            end
        end

        if ~isempty(warpedOut)
            movefile(warpedOut, finalMask);
            fprintf('  Cluster %02d → %s\n', c, finalMask);
        else
            warning('  Cluster %02d not produced for %s.', c, subjName);
        end
    end
    warpedSubs{end+1} = subjName; %#ok<AGROW>
end

mega_subject_report(fullfile(outputDir, sprintf('%s_subjects_native_masks.tsv', opt.outPrefix)), ...
    bidsPath, warpedSubs, skippedSubs, skippedWhy);
fprintf('\nDone.\n');
end


%% =========================================================================
%  Inline ternary
%% =========================================================================
function s = tern(cond, a, b)
if cond; s = a; else; s = b; end
end

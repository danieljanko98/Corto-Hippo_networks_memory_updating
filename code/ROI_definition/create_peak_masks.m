function create_peak_masks(bidsPath, glmType, contrastNames, groupGLMDir, varargin)
% CREATE_PEAK_MASKS  Group-level cluster masks warped to each subject's native space.
%
% Approach:
%   1. Load the GROUP-level SPM.mat and apply threshold (voxel p uncorrected +
%      cluster-level FWE) to identify surviving clusters in MNI space.
%   2. Save each surviving cluster as a binary NIfTI in MNI space.
%   3. For each subject, apply the INVERSE of their normalisation deformation
%      (MNI -> native EPI) to transform the cluster masks to native space.
%
% Usage:
%   create_peak_masks(bidsPath, 'feedback', {'Update_gt_NoUpdate'}, groupGLMDir)
%   create_peak_masks(bidsPath, 'feedback', {'Update_gt_NoUpdate'}, groupGLMDir, ...
%       'pCFT', 0.001, 'clusterAlpha', 0.05, 'minClusterK', 25)
%
% Required:
%   bidsPath      - BIDS root directory
%   glmType       - GLM label, e.g. 'feedback'
%   contrastNames - cell array of contrast names (must match SPM.xCon.name)
%   groupGLMDir   - path to the group-level GLM folder containing SPM.mat
%
% Optional name-value pairs:
%   'pCFT'         voxel-level uncorrected p threshold (default 0.001)
%   'clusterAlpha' cluster-level alpha (default 0.05)
%   'clusterCorr'  'FWE' | 'FDR' | 'none'   (default 'FWE')
%                  FWE uses spm_P_RF over the full search volume. FDR applies
%                  Benjamini-Hochberg to the RFT uncorrected cluster p-values,
%                  which is markedly more permissive — the counts for all
%                  three are printed so the difference is visible.
%   'minClusterK'  minimum cluster size in voxels as pre-filter (default 25)
%   'subfolder'    optional subdirectory under both the MNI and native mask
%                  folders, e.g. 'Frontal'    (default '')
%                  Applied to BOTH, so extraction and warping stay in step.
%   'skipExtraction' true = do not threshold; warp whatever .nii files are
%                  already in the MNI mask folder    (default false)
%   'defDir'       directory pattern for deformation fields relative to
%                  derivatives/preprocessing/sub-XX/  (default: that folder)
%   'defPattern'   file pattern for forward deformation field (default 'y_*.nii')
%   'epiPattern'   file pattern for native-space reference image used to
%                  set output voxel grid (default 'meanra*.nii')
%   'subIDs'       cell array of subject IDs; empty -> read participants.tsv

%% -------------------------------------------------------------------------
%  Parse inputs
%% -------------------------------------------------------------------------
p = inputParser;
addRequired(p,  'bidsPath',      @ischar);
addRequired(p,  'glmType',       @ischar);
addRequired(p,  'contrastNames', @iscell);
addRequired(p,  'groupGLMDir',   @ischar);
addParameter(p, 'pCFT',         0.001,       @isnumeric);
addParameter(p, 'clusterAlpha', 0.05,        @isnumeric);
addParameter(p, 'clusterCorr',  'FWE',       @(x) ischar(x)||isstring(x));
addParameter(p, 'subfolder',    '',          @(x) ischar(x)||isstring(x));
addParameter(p, 'skipExtraction', false,     @islogical);
addParameter(p, 'minClusterK',  25,          @isnumeric);  % easy to change
addParameter(p, 'defDir',       '',          @ischar);
addParameter(p, 'defPattern',   'y_*.nii',   @ischar);
addParameter(p, 'epiPattern',   '*_meanfunc.nii', @ischar);
addParameter(p, 'subIDs',       {},          @iscell);
% 'warp' false: only threshold the group map and write the MNI cluster masks
% and peaks_summary.txt (used for the automatic cluster reports).
addParameter(p, 'warp',         true,        @islogical);
% 'mniOutDir': where the MNI cluster masks and summary go. Default
% derivatives/masks/MNI/<glmType>/<contrast>/<subfolder>.
addParameter(p, 'mniOutDir',    '',          @(x) ischar(x)||isstring(x));
parse(p, bidsPath, glmType, contrastNames, groupGLMDir, varargin{:});
opt = p.Results;

if ~exist('spm', 'file')
    error('SPM12 not found on MATLAB path.');
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);

%% -------------------------------------------------------------------------
%  Subject list
%% -------------------------------------------------------------------------
if isempty(opt.subIDs)
    partFile = fullfile(bidsPath, 'rawdata', 'participants.tsv');
    if ~exist(partFile, 'file')
        error('participants.tsv not found: %s', partFile);
    end
    tbl    = readtable(partFile, 'FileType', 'text', 'Delimiter', '\t');
    subIDs = tbl.participant_id;
    if isnumeric(subIDs)
        subIDs = arrayfun(@(x) sprintf('sub-%02d', x), subIDs, 'UniformOutput', false);
    elseif isstring(subIDs) || iscategorical(subIDs)
        subIDs = cellstr(subIDs);
    end
else
    subIDs = opt.subIDs;
end
for si = 1:numel(subIDs)
    if ~strncmp(subIDs{si}, 'sub-', 4)
        subIDs{si} = ['sub-' subIDs{si}];
    end
end
fprintf('Subjects to process: %d\n', numel(subIDs));

%% -------------------------------------------------------------------------
%  Main loop: contrast by contrast
%% -------------------------------------------------------------------------
for cIdx = 1:numel(contrastNames)
    contrastName = contrastNames{cIdx};
    fprintf('\n========== Contrast %d/%d: %s ==========\n', ...
        cIdx, numel(contrastNames), contrastName);

    % -- Step 1: extract group-level cluster masks in MNI space ------------
    mniMaskDir = fullfile(bidsPath, 'derivatives', 'masks', 'MNI', ...
        glmType, contrastName, opt.subfolder);
    if ~isempty(char(opt.mniOutDir)); mniMaskDir = char(opt.mniOutDir); end
    if ~exist(mniMaskDir, 'dir'); mkdir(mniMaskDir); end

    if opt.skipExtraction
        % Use masks already sitting in mniMaskDir rather than thresholding.
        % Kept as an option because this was previously the only behaviour,
        % with the extraction commented out.
        fprintf('  skipExtraction: using existing masks in %s\n', mniMaskDir);
        clusterFiles = cellstr(spm_select('FPList', mniMaskDir, '.*\.nii$'));
        clusterFiles = clusterFiles(~cellfun(@isempty, clusterFiles));
    else
        clusterFiles = extract_group_clusters(groupGLMDir, contrastName, ...
            mniMaskDir, opt);
    end

    if isempty(clusterFiles)
        fprintf('  No surviving clusters -- skipping all subjects.\n');
        continue;
    end
    fprintf('  %d cluster mask(s) in MNI space.\n', numel(clusterFiles));
    if ~opt.warp
        fprintf('  warp=false: MNI masks and summary only, no native warping.\n');
        continue;
    end
    warpedSubs = {}; skippedSubs = {}; skippedWhy = {};

    % -- Step 2: warp each cluster mask to every subject's native space ----
    for sIdx = 1:numel(subIDs)
        subLabel = subIDs{sIdx};
        fprintf('  [%d/%d] %s\n', sIdx, numel(subIDs), subLabel);

        preprocDir = fullfile(bidsPath, 'derivatives', 'preprocessing', subLabel);
        if ~isempty(opt.defDir)
            preprocDir = fullfile(preprocDir, opt.defDir);
        end

        % Forward deformation field (y_*.nii)  native->MNI
        defFiles = spm_select('FPList', preprocDir, ['^' strrep(opt.defPattern,'*','.*') '$']);
        if isempty(defFiles)
            warning('    Deformation field not found (%s) -- skipping.', opt.defPattern);
            skippedSubs{end+1} = subLabel; skippedWhy{end+1} = ['no deformation field ' opt.defPattern]; %#ok<AGROW>
            continue;
        end
        defFile = deblank(defFiles(1,:));

        % Reference image that defines native EPI voxel grid
        epiFiles = spm_select('FPList', preprocDir, ['^' strrep(opt.epiPattern,'*','.*') '$']);
        if isempty(epiFiles)
            warning('    EPI reference not found (%s) -- skipping.', opt.epiPattern);
            skippedSubs{end+1} = subLabel; skippedWhy{end+1} = ['no EPI reference ' opt.epiPattern]; %#ok<AGROW>
            continue;
        end
        epiRef = deblank(epiFiles(1,:));

        outDir = fullfile(bidsPath, 'derivatives', 'masks', 'native', ...
            subLabel, glmType, contrastName, opt.subfolder);
        if ~exist(outDir, 'dir')
            [ok, msg] = mkdir(outDir);
            if ~ok
                warning('    Could not create output directory: %s\n    %s -- skipping.', outDir, msg);
                continue;
            end
        end
        % Warp the masks produced above. Previously this re-read a separately
        % constructed path with 'Frontal' hardcoded, which did not match where
        % extraction writes — the reason the extraction step had been disabled.
        fprintf('    Warping %d MNI mask(s).\n', numel(clusterFiles));
        try
            warp_masks_to_native(clusterFiles, defFile, epiRef, outDir);
        catch ME
            warning('    Warp failed for %s: %s -- skipping.', subLabel, ME.message);
            skippedSubs{end+1} = subLabel; skippedWhy{end+1} = ['warp failed: ' ME.message]; %#ok<AGROW>
            continue;
        end
        warpedSubs{end+1} = subLabel; %#ok<AGROW>

        fprintf('    Native masks saved: %s\n', outDir);
    end
    mega_subject_report(fullfile(mniMaskDir, 'subjects_native_masks.tsv'), ...
        bidsPath, warpedSubs, skippedSubs, skippedWhy);
end

fprintf('\nDone.\n');
end  % create_peak_masks


%% =========================================================================
%  Step 1: Group-level cluster extraction (MNI space)
%% =========================================================================

function clusterFiles = extract_group_clusters(groupGLMDir, contrastName, ...
    mniMaskDir, opt)
% Threshold the group-level T-map, apply cluster FWE, save binary masks.

clusterFiles = {};

spmMatFile = fullfile(groupGLMDir, 'SPM.mat');
if ~exist(spmMatFile, 'file')
    error('Group SPM.mat not found: %s', spmMatFile);
end

% Load SPM to find contrast index (needed by spm_getSPM)
tmp  = load(spmMatFile, 'SPM');
cIdx = find_contrast_index(tmp.SPM, contrastName);
if isempty(cIdx)
    error('Contrast "%s" not found in group SPM. Available: %s', ...
        contrastName, strjoin({tmp.SPM.xCon.name}, ', '));
end

% Call spm_getSPM non-interactively -- same as results viewer
xSPM_in = struct(...
    'swd',       groupGLMDir,  ...
    'Ic',        cIdx,         ...
    'n',         1,            ...
    'Im',        [],           ...
    'pm',        [],           ...
    'Ex',        [],           ...
    'u',         opt.pCFT,     ...  % uncorrected voxel p
    'thresDesc', 'none',       ...
    'k',         0);

[~, xSPM] = spm_getSPM(xSPM_in);

% Echo what SPM actually applied, so the run can be compared directly against
% the Results GUI header. A mismatch here means the two are not doing the same
% thing, and nothing further in the script can be trusted.
fprintf('  Contrast used   : #%d "%s"  (%s)\n', cIdx, tmp.SPM.xCon(cIdx).name, ...
    tmp.SPM.xCon(cIdx).STAT);
fprintf('  Threshold applied: %s, u = %.4f -> statistic %.3f, df = [%s]\n', ...
    xSPM_in.thresDesc, opt.pCFT, xSPM.u, num2str(xSPM.df));
fprintf('  Extent in getSPM : k = %d voxels (script filters separately at %d)\n', ...
    xSPM_in.k, opt.minClusterK);

if isempty(xSPM.Z)
    fprintf('  No suprathreshold voxels at p < %.4f.\n', opt.pCFT);
    return;
end

% Cluster labelling
A    = spm_clusters(xSPM.XYZ);
nRaw = max(A);
clusterSizes = accumarray(A(:), 1);

% Pre-filter by minimum extent
prefilter = find(clusterSizes >= opt.minClusterK);
fprintf('  Group: %d suprathreshold voxels | Clusters >= %d vox: %d of %d\n', ...
    numel(xSPM.Z), opt.minClusterK, numel(prefilter), nRaw);

% All cluster sizes, largest first, so minClusterK can be chosen from the data
% rather than guessed. Printed before any p-value is computed.
szSorted = sort(clusterSizes, 'descend');
fprintf('  Cluster sizes (voxels), largest first: %s%s\n', ...
    strjoin(arrayfun(@(x) sprintf('%d', x), szSorted(1:min(15, end))', 'uni', 0), ' '), ...
    ternary_local(numel(szSorted) > 15, ' ...', ''));

% Cluster-level statistics from spm_P_RF, using xSPM's own search-volume
% fields. A single call returns BOTH p-values:
%   P - corrected,   P(C >= c | K >= k) over the search volume  -> FWE
%   p - uncorrected, P(K >= k) for a single cluster             -> feeds FDR
reselVol     = prod(xSPM.FWHM);
clusterPvals = nan(nRaw, 1);   % the p used for selection, per clusterCorr
pFWEall      = nan(nRaw, 1);
pUncAll      = nan(nRaw, 1);

for ci = 1:numel(prefilter)
    label = prefilter(ci);
    k_res = clusterSizes(label) / reselVol;
    try
        [pFWEall(label), pUncAll(label)] = ...
            spm_P_RF(1, k_res, xSPM.u, xSPM.df, xSPM.STAT, xSPM.R, xSPM.n);
    catch ME
        warning('  spm_P_RF failed (cluster %d): %s', label, ME.message);
    end
end

switch upper(strtrim(char(opt.clusterCorr)))
    case 'FWE'
        clusterPvals = pFWEall;
    case 'FDR'
        % Benjamini-Hochberg across the pre-filtered clusters only.
        % NOTE: cluster-level uncorrected p from RFT is small for any cluster
        % of reasonable extent, so FDR here is far more permissive than FWE
        % and can retain nearly every cluster. SPM12 deprecated cluster-level
        % FDR for this reason. Check the counts printed below before using it.
        clusterPvals(prefilter) = bh_fdr_local(pUncAll(prefilter));
    case 'NONE'
        clusterPvals = pUncAll;
    otherwise
        error('clusterCorr must be ''FWE'', ''FDR'' or ''none''.');
end

% Extent-only mode: clusterAlpha >= 1 means selection is by size alone, so a
% cluster is kept even if spm_P_RF failed and its p is NaN. Without this a
% failed RFT call silently discards clusters that the extent filter accepted.
extentOnly = opt.clusterAlpha >= 1;

validLabels = [];
for ci = 1:numel(prefilter)
    label = prefilter(ci);
    if extentOnly
        validLabels(end+1) = label;  %#ok<AGROW>
    elseif ~isnan(clusterPvals(label)) && clusterPvals(label) <= opt.clusterAlpha
        validLabels(end+1) = label;  %#ok<AGROW>
    end
end

fprintf('  Clusters surviving %s p < %.2f: %d of %d\n', ...
    upper(char(opt.clusterCorr)), opt.clusterAlpha, numel(validLabels), numel(prefilter));
fprintf('    (for comparison: FWE would retain %d, uncorrected %d)\n', ...
    sum(pFWEall(prefilter) <= opt.clusterAlpha), ...
    sum(pUncAll(prefilter) <= opt.clusterAlpha));

if isempty(validLabels); return; end

% Reconstruct volume header from T-map for writing masks
tMapRel = tmp.SPM.xCon(cIdx).Vspm.fname;
if isabs_path(tMapRel)
    tMapFile = tMapRel;
else
    tMapFile = fullfile(tmp.SPM.swd, tMapRel);
end
Vt      = spm_vol(tMapFile);
volDims = Vt.dim(1:3);

% Write a binary NIfTI for each surviving cluster + one combined mask
peakSummary     = struct();
allClustersMask = zeros(volDims);

for ci = 1:numel(validLabels)
    label    = validLabels(ci);
    inClust  = (A == label);
    voxCoords= xSPM.XYZ(:, inClust);   % 3 x k
    Zvals    = xSPM.Z(inClust);

    % Build binary volume from voxel coordinates
    clusterVol = zeros(volDims);
    for v = 1:size(voxCoords, 2)
        clusterVol(voxCoords(1,v), voxCoords(2,v), voxCoords(3,v)) = 1;
    end

    % Peak
    [peakT, peakIdx] = max(Zvals);
    peakMM = Vt.mat * [voxCoords(:, peakIdx); 1];
    peakMM = peakMM(1:3);

    % Label everything with the correction actually applied. Previously the
    % printout, the summary field and the mask description all said "FWE"
    % regardless of clusterCorr, which made an FDR run indistinguishable
    % from an FWE one.
    corrLbl = upper(strtrim(char(opt.clusterCorr)));

    fprintf('  Cluster %d: k=%d | T=%.2f | p_%s=%.4f | [%+.1f %+.1f %+.1f] mm\n', ...
        ci, clusterSizes(label), peakT, corrLbl, clusterPvals(label), ...
        peakMM(1), peakMM(2), peakMM(3));

    peakSummary(ci).cluster_idx  = ci;
    peakSummary(ci).cluster_size = clusterSizes(label);
    peakSummary(ci).peak_T       = peakT;
    peakSummary(ci).correction   = corrLbl;
    peakSummary(ci).p_corrected  = clusterPvals(label);
    peakSummary(ci).p_FWE        = pFWEall(label);   % always reported too
    peakSummary(ci).p_unc        = pUncAll(label);
    peakSummary(ci).peak_mm      = peakMM';

    fname = fullfile(mniMaskDir, sprintf('cluster_%02d_MNI_mask.nii', ci));
    save_mask(clusterVol, Vt, fname, ...
        sprintf('%s_cl%02d_k%d_p%s%.3f', contrastName, ci, ...
                clusterSizes(label), corrLbl, clusterPvals(label)));
    clusterFiles{end+1} = fname;  %#ok<AGROW>

    allClustersMask = allClustersMask | clusterVol;
end

% Combined mask
allFile = fullfile(mniMaskDir, 'all_clusters_MNI.nii');
save_mask(allClustersMask, Vt, allFile, sprintf('%s_all_clusters', contrastName));
clusterFiles{end+1} = allFile;

% Summary files
save(fullfile(mniMaskDir, 'peaks_summary.mat'), 'peakSummary');
write_peaks_txt(fullfile(mniMaskDir, 'peaks_summary.txt'), contrastName, peakSummary, opt);
end


%% =========================================================================
%  Step 2: Warp MNI cluster masks to native EPI space
%% =========================================================================

function warp_masks_to_native(clusterFiles, defFile, epiRef, outDir)
% Apply inverse of the subject's forward deformation (y_*.nii) to each MNI
% cluster mask. Output is resliced to the native EPI grid.
%
% Uses nearest-neighbour interpolation (interp=0) to preserve binary values.

% Ensure output directory exists (SPM will not create it)
if ~exist(outDir, 'dir')
    [ok, msg] = mkdir(outDir);
    if ~ok
        error('warp_masks_to_native: could not create output directory:\n  %s\n  %s', outDir, msg);
    end
end

% Ensure cellstr (spm_select returns char array; extract_group_clusters returns cell)
if ischar(clusterFiles)
    clusterFiles = cellstr(clusterFiles);
end
clusterFiles = clusterFiles(~cellfun(@isempty, clusterFiles));

matlabbatch = {};
matlabbatch{1}.spm.util.defs.comp{1}.inv.comp{1}.def = {defFile};
matlabbatch{1}.spm.util.defs.comp{1}.inv.space        = {epiRef};
matlabbatch{1}.spm.util.defs.out{1}.pull.fnames       = clusterFiles(:);
matlabbatch{1}.spm.util.defs.out{1}.pull.savedir.saveusr = {outDir};
matlabbatch{1}.spm.util.defs.out{1}.pull.interp       = 0;   % nearest-neighbour
matlabbatch{1}.spm.util.defs.out{1}.pull.mask         = 0;
matlabbatch{1}.spm.util.defs.out{1}.pull.fwhm         = [0 0 0];
matlabbatch{1}.spm.util.defs.out{1}.pull.prefix       = '';

spm_jobman('run', matlabbatch);
end


%% =========================================================================
%  Helper: find contrast index (exact -> case-insensitive -> substring)
%% =========================================================================

function cIdx = find_contrast_index(SPM, contrastName)
% Exact match first. The looser fallbacks WARN, because silently selecting a
% different contrast than the one named is the hardest kind of error to spot:
% everything downstream runs normally on the wrong map.
names = {SPM.xCon.name};

cIdx = find(strcmp(names, contrastName));
if ~isempty(cIdx); cIdx = cIdx(1); return; end

cIdx = find(strcmpi(names, contrastName));
if ~isempty(cIdx)
    cIdx = cIdx(1);
    warning('Contrast "%s" matched "%s" only ignoring case.', ...
        contrastName, names{cIdx});
    return;
end

cnLow = lower(contrastName);
hit   = find(cellfun(@(n) contains(lower(n), cnLow), names));
if ~isempty(hit)
    cIdx = hit(1);
    warning(['Contrast "%s" not found exactly. Using "%s" (substring match).\n' ...
             '         %d contrast(s) matched: %s\n' ...
             '         Check this is the map you intend.'], ...
             contrastName, names{cIdx}, numel(hit), strjoin(names(hit), ', '));
    return;
end
cIdx = [];
end


%% =========================================================================
%  Helper: absolute-path check
%% =========================================================================

function tf = isabs_path(p)
tf = ~isempty(p) && (p(1) == '/' || p(1) == filesep || ...
    (numel(p) >= 2 && p(2) == ':'));
end


%% =========================================================================
%  Helper: save binary mask as NIfTI (header from Vref)
%% =========================================================================

function save_mask(maskVol, Vref, outFile, descrip)
Vout         = Vref;
Vout.fname   = outFile;
Vout.dt      = [spm_type('uint8') 0];
Vout.descrip = descrip;
Vout.pinfo   = [1; 0; 0];
if numel(Vout.dim) > 3; Vout.dim = Vout.dim(1:3); end
spm_write_vol(Vout, uint8(maskVol > 0));
end


%% =========================================================================
%  Helper: write peak summary text file
%% =========================================================================

function write_peaks_txt(outFile, contrastName, peakSummary, opt)
fid = fopen(outFile, 'w');
fprintf(fid, 'Group-level cluster summary\n');
fprintf(fid, '===========================\n');
fprintf(fid, 'Contrast       : %s\n', contrastName);
fprintf(fid, 'CFT            : p < %.4f uncorrected\n', opt.pCFT);
corrLbl = upper(strtrim(char(opt.clusterCorr)));
fprintf(fid, 'Cluster thresh : %s p < %.2f  (pre-filter: k >= %d voxels)\n', ...
    corrLbl, opt.clusterAlpha, opt.minClusterK);
fprintf(fid, '\n');
% Both the applied correction and the raw FWE / uncorrected values are listed,
% so a table produced under FDR cannot be mistaken for an FWE one.
fprintf(fid, '%-8s  %-10s  %-8s  %-10s  %-8s  %-8s  %-6s  %-6s  %-6s\n', ...
    'Cluster', 'Size(vox)', 'Peak T', ['p_' corrLbl], 'p_FWE', 'p_unc', ...
    'X(mm)', 'Y(mm)', 'Z(mm)');
fprintf(fid, '%s\n', repmat('-', 1, 85));
for ci = 1:numel(peakSummary)
    mm = peakSummary(ci).peak_mm;
    fprintf(fid, '%-8d  %-10d  %-8.2f  %-10.4f  %-8.4f  %-8.4f  %-+6.1f  %-+6.1f  %-+6.1f\n', ...
        peakSummary(ci).cluster_idx, ...
        peakSummary(ci).cluster_size, ...
        peakSummary(ci).peak_T, ...
        peakSummary(ci).p_corrected, ...
        peakSummary(ci).p_FWE, ...
        peakSummary(ci).p_unc, ...
        mm(1), mm(2), mm(3));
end
fclose(fid);
end


%% =========================================================================
%  Benjamini-Hochberg FDR — adjusted p-values, NaNs preserved
%% =========================================================================
function q = bh_fdr_local(p)
q  = nan(size(p));
ok = ~isnan(p);
pv = p(ok);
m  = numel(pv);
if m == 0; return; end
[ps, idx] = sort(pv(:));
qs = min(1, flipud(cummin(flipud(ps .* m ./ (1:m)'))));
qv = nan(m, 1);
qv(idx) = qs;
q(ok) = qv;
end


%% =========================================================================
function o = ternary_local(c, a, b)
if c; o = a; else; o = b; end
end

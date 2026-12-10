function T = extract_contrast_values(bidsPath, analysisType, varargin)
% EXTRACT_CONTRAST_VALUES  One activation value per subject per contrast per ROI.
%
% Reads the first-level contrast images produced by a GLM and averages them
% within ROI masks, giving a table you can correlate with behaviour, plot, or
% hand to another package.
%
% Contrasts are resolved BY NAME from each subject's SPM.mat, not by index.
% Subjects can legitimately have different contrast counts — one with no
% correct UPDATE trials will be missing those contrasts entirely — so a fixed
% index would silently read the wrong image.
%
% SPACE
% Native con_*.nii pair with the native masks in rois_coreg/, and normalised
% wcon_*.nii pair with MNI masks. The script checks that the contrast image
% and each mask share a voxel grid and refuses to proceed if they do not,
% rather than resampling silently. Set 'reslice' to true to allow
% nearest-neighbour resampling of the mask onto the image grid.
%
% CIRCULARITY
% Anatomical ROIs — hippocampal subfields, an atlas parcel — are independent of
% the data and safe. An ROI defined from the second level of the SAME contrast
% is not: extracting from it and testing again is double-dipping, and even the
% effect size is biased upward. Values extracted that way are for plotting the
% direction of an already-established effect, never for a new test.
%
% USAGE
%   T = extract_contrast_values(bids, 'correct_incorrect')
%   T = extract_contrast_values(bids, 'cue_fb', 'contrasts', {'Cue_gt_Feedback'})
%   T = extract_contrast_values(bids, 'correct_incorrect', 'image', 'wcon', ...
%           'maskDir', '/path/to/mni_masks')
%
% Optional name-value pairs
%   'contrasts'  : cell array of names; {} = every contrast found  (default: {})
%   'image'      : 'con' | 'wcon'                                  (default: 'con')
%   'maskDir'    : folder of .nii masks; '' = rois_coreg/<sub>/    (default: '')
%                  SUB anywhere in the path is replaced by the subject label,
%                  e.g. .../masks/native/SUB/ParametricModul
%   'roiInclude' : mask base names to keep; {} = all               (default: {})
%   'stat'       : 'mean' | 'eigenvariate'                         (default: 'mean')
%   'reslice'    : allow nearest-neighbour mask resampling         (default: false)
%   'outFile'    : output .xlsx; '' = derivatives/contrast_values/ (default: '')
%
% Daniel Janko, 2026

%% ── Config ───────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p, 'bidsPath',     @(x) ischar(x)||isstring(x));
addRequired(p, 'analysisType', @(x) ischar(x)||isstring(x));
addParameter(p, 'contrasts',  {},     @iscell);
addParameter(p, 'image',      'con',  @(x) ischar(x)||isstring(x));
addParameter(p, 'maskDir',    '',     @(x) ischar(x)||isstring(x));
addParameter(p, 'roiInclude', {},     @iscell);
addParameter(p, 'stat',       'mean', @(x) ischar(x)||isstring(x));
addParameter(p, 'reslice',    false,  @islogical);
% Largest tolerated displacement, in mm, between where the mask and the
% contrast place the same voxel. Sub-voxel by design: NIfTI headers store the
% affine in float32, so identical volumes routinely disagree in the fourth
% decimal without being in different spaces.
addParameter(p, 'gridTol',    0.05,   @isnumeric);
addParameter(p, 'outFile',    '',     @(x) ischar(x)||isstring(x));
parse(p, bidsPath, analysisType, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);
aType    = char(opt.analysisType);
imgPre   = lower(char(opt.image));
assert(ismember(imgPre, {'con','wcon'}), 'image must be ''con'' or ''wcon''.');
statMode = lower(char(opt.stat));
assert(ismember(statMode, {'mean','eigenvariate'}), ...
    'stat must be ''mean'' or ''eigenvariate''.');

if isempty(which('spm')); error('SPM12 not found on the MATLAB path (run through run_step, which adds it from mega_config).'); end
spm('defaults', 'fmri');

outFile = char(opt.outFile);
if isempty(outFile)
    od = fullfile(bidsPath, 'derivatives', 'contrast_values');
    if ~exist(od, 'dir'); mkdir(od); end
    outFile = fullfile(od, sprintf('contrast_values_%s.xlsx', aType));
end

fprintf('=== Extract contrast values: %s ===\n', aType);
fprintf('Image type : %s_*.nii\n', imgPre);
fprintf('Statistic  : %s\n\n', statMode);

%% ── Subjects ─────────────────────────────────────────────────────────────
hits = dir(fullfile(bidsPath, 'derivatives', 'firstlevel', 'sub-*', aType, 'SPM.mat'));
if isempty(hits)
    hits = dir(fullfile(bidsPath, 'derivatives', 'firstlevelIndividual', ...
        'sub-*', aType, 'SPM.mat'));
end
if isempty(hits)
    error(['No SPM.mat found for analysis "%s" under derivatives/firstlevel ' ...
           'or derivatives/firstlevelIndividual.'], aType);
end
nSubs = numel(hits);
fprintf('Found %d subjects.\n', nSubs);

rows    = {};
skipped = {};

for s = 1:nSubs
    subDir = hits(s).folder;
    [~, subLabel] = fileparts(fileparts(subDir));

    tmp = load(fullfile(subDir, 'SPM.mat'), 'SPM');
    if ~isfield(tmp.SPM, 'xCon') || isempty(tmp.SPM.xCon)
        fprintf('  %-12s no contrasts estimated - skipped\n', subLabel);
        skipped{end+1} = subLabel; %#ok<AGROW>
        continue;
    end
    conNames = {tmp.SPM.xCon.name};

    wanted = opt.contrasts;
    if isempty(wanted); wanted = conNames; end

    % ---- Masks for this subject ----------------------------------------
    % SUB is a placeholder for the subject label, so one path can point at
    % per-subject native mask folders. Matches the convention in
    % extract_roi_betas_from_trial_nii.m.
    md = strrep(char(opt.maskDir), 'SUB', subLabel);
    if isempty(md)
        md = fullfile(bidsPath, 'derivatives', 'rois_coreg', subLabel);
    end
    if ~exist(md, 'dir')
        fprintf('  %-12s no mask directory (%s) - skipped\n', subLabel, md);
        skipped{end+1} = subLabel; %#ok<AGROW>
        continue;
    end
    mf = dir(fullfile(md, '*.nii'));
    if ~isempty(opt.roiInclude)
        base = cell(1, numel(mf));
        for k = 1:numel(mf); [~, base{k}] = fileparts(mf(k).name); end
        mf = mf(ismember(base, opt.roiInclude));
    end
    if isempty(mf)
        fprintf('  %-12s no masks matched - skipped\n', subLabel);
        skipped{end+1} = subLabel; %#ok<AGROW>
        continue;
    end

    nDone = 0;
    for c = 1:numel(wanted)
        cName  = wanted{c};
        conIdx = find(strcmp(conNames, cName), 1);
        if isempty(conIdx); continue; end

        conFile = fullfile(subDir, sprintf('%s_%04d.nii', imgPre, conIdx));
        if ~exist(conFile, 'file')
            if strcmp(imgPre, 'wcon')
                fprintf(['  %-12s %s missing - run normalise_contrasts(%s, bids, ' ...
                         '{''%s''})\n'], subLabel, sprintf('wcon_%04d.nii', conIdx), ...
                         subLabel, aType);
            end
            continue;
        end

        Vc = spm_vol(conFile);
        Yc = spm_read_vols(Vc);

        for m = 1:numel(mf)
            maskFile = fullfile(mf(m).folder, mf(m).name);
            [~, roiName] = fileparts(mf(m).name);

            Vm = spm_vol(maskFile);

            % What matters is whether voxel (i,j,k) of the mask sits at the
            % same place in the world as voxel (i,j,k) of the contrast, not
            % whether two float32 headers are bit-identical. Comparing the
            % affines element-wise at 1e-4 fails on rounding alone; comparing
            % where the volume's eight corners land is the physical question.
            sameDim  = isequal(Vm.dim, Vc.dim);
            cornerMM = NaN;
            if sameDim
                d = Vc.dim;
                cs = [1 1 1; d(1) 1 1; 1 d(2) 1; 1 1 d(3); ...
                      d(1) d(2) 1; d(1) 1 d(3); 1 d(2) d(3); d]';
                cs(4,:) = 1;
                cornerMM = max(sqrt(sum((Vm.mat*cs - Vc.mat*cs).^2, 1)));
            end
            sameGrid = sameDim && cornerMM <= opt.gridTol;

            if sameGrid
                Ym = spm_read_vols(Vm) > 0;
                if cornerMM > 1e-4
                    fprintf(['  %-12s %s: headers differ by %.4f mm, within ' ...
                             'tolerance - sampled directly\n'], ...
                             subLabel, roiName, cornerMM);
                end
            elseif opt.reslice
                Ym = resample_mask(Vm, Vc) > 0;
            elseif sameDim
                error(['Grid mismatch for %s / %s.\n' ...
                       '  Dimensions agree (%s) but the affines place the ' ...
                       'volumes %.3f mm apart\n  (tolerance %.3f mm), so the ' ...
                       'mask does not overlay the contrast.\n' ...
                       '  If that displacement is negligible for your voxel ' ...
                       'size, raise ''gridTol''.\n' ...
                       '  If it is real, the mask is in a different space - ' ...
                       'pass ''reslice'', true.'], ...
                       subLabel, roiName, mat2str(Vc.dim), cornerMM, opt.gridTol);
            else
                error(['Grid mismatch for %s / %s.\n' ...
                       '  contrast dim %s, mask dim %s\n' ...
                       'Native con_*.nii need native masks (rois_coreg); ' ...
                       'wcon_*.nii need MNI masks.\n' ...
                       'Pass ''reslice'', true to resample the mask instead.'], ...
                       subLabel, roiName, mat2str(Vc.dim), mat2str(Vm.dim));
            end

            v = Yc(Ym);
            v = v(~isnan(v) & v ~= 0);       % 0 outside the GLM's implicit mask
            nVox = numel(v);
            if nVox == 0
                rows(end+1, :) = {subLabel, aType, cName, roiName, 0, ...
                    NaN, NaN, NaN}; %#ok<AGROW>
                continue;
            end

            if strcmp(statMode, 'eigenvariate')
                val = first_eigenvariate(Yc, Ym);
            else
                val = mean(v);
            end

            rows(end+1, :) = {subLabel, aType, cName, roiName, nVox, ...
                val, std(v), median(v)}; %#ok<AGROW>
            nDone = nDone + 1;
        end
    end

    fprintf('  %-12s %d contrast x ROI values\n', subLabel, nDone);
end

if isempty(rows)
    error('No values extracted. Check the contrast names and mask directory.');
end

%% ── Tables ───────────────────────────────────────────────────────────────
T = cell2table(rows, 'VariableNames', ...
    {'participant','analysis','contrast','ROI','n_voxels','value','sd','median'});

if exist(outFile, 'file'); delete(outFile); end
writetable(T, outFile, 'Sheet', 'Long');

% Wide layout: one row per subject, one column per contrast x ROI. This is the
% shape you want for correlating with a behavioural measure.
key  = strcat(T.contrast, '__', T.ROI);
uKey = unique(key, 'stable');
uSub = unique(T.participant, 'stable');
W    = nan(numel(uSub), numel(uKey));
for i = 1:height(T)
    W(strcmp(uSub, T.participant{i}), strcmp(uKey, key{i})) = T.value(i);
end
Twide = array2table(W, 'VariableNames', ...
    matlab.lang.makeValidName(uKey), 'RowNames', uSub);
writetable(Twide, outFile, 'Sheet', 'Wide', 'WriteRowNames', true);

writecell({ ...
 'Script',     [mfilename('fullpath') '.m']; ...
 'Run date',   char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')); ...
 'Analysis',   aType; ...
 'Image',      sprintf('%s_*.nii', imgPre); ...
 'Statistic',  statMode; ...
 'Subjects',   numel(unique(T.participant)); ...
 'Contrasts',  strjoin(unique(T.contrast)', ' | '); ...
 'Value',      'Mean contrast estimate across voxels in the mask'; ...
 'Zero voxels','Excluded — 0 marks outside the GLM implicit mask'; ...
 'CIRCULARITY','Safe for anatomical ROIs. An ROI taken from the same contrast''s second level is not independent; use those values for plotting only'; ...
 }, outFile, 'Sheet', 'Metadata');

%% ── Report ───────────────────────────────────────────────────────────────
fprintf('\n--- Mean across subjects ---\n');
uc = unique(T.contrast, 'stable');
for c = 1:numel(uc)
    fprintf('%s\n', uc{c});
    sub = T(strcmp(T.contrast, uc{c}), :);
    ur  = unique(sub.ROI, 'stable');
    for r = 1:numel(ur)
        v = sub.value(strcmp(sub.ROI, ur{r}));
        v = v(~isnan(v));
        if isempty(v); continue; end
        fprintf('   %-24s %7.4f  (SD %.4f, n = %d)\n', ur{r}, mean(v), std(v), numel(v));
    end
end

if ~isempty(skipped)
    fprintf('\nSkipped: %s\n', strjoin(unique(skipped), ', '));
end
fprintf('\nWritten: %s\n', outFile);
end


%% =========================================================================
function Ym = resample_mask(Vm, Vc)
% Nearest-neighbour sample of the mask onto the contrast image grid.
Ym = zeros(Vc.dim);
for z = 1:Vc.dim(3)
    M = Vc.mat * spm_matrix([0 0 z]) / Vm.mat;
    Ym(:, :, z) = spm_slice_vol(Vm, M, Vc.dim(1:2), 0);   % 0 = nearest neighbour
end
end


%% =========================================================================
function val = first_eigenvariate(Y, mask)
% SPM-style VOI summary: first eigenvariate, sign-matched to the ROI mean.
idx = find(mask);
y   = Y(idx);
y   = y(:);
ok  = ~isnan(y);
if sum(ok) < 2; val = mean(y(ok)); return; end
y = y(ok) - mean(y(ok));
[u, ~, ~] = svd(y, 'econ');
val = u(:, 1)' * y;
if val * mean(Y(idx(ok))) < 0; val = -val; end
end

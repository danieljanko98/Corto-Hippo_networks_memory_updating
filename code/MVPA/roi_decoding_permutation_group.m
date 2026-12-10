function group = roi_decoding_permutation_group(bidsPath, varargin)
% ROI_DECODING_PERMUTATION_GROUP  Group permutation test for ROI decoding.
%
% Aggregates roi_decoding_permutation.m. Builds a null distribution of the
% GROUP MEAN balanced accuracy and tests the observed group mean against it.
%
% Usage
%   group = roi_decoding_permutation_group('/data/projects/mega')
%   group = roi_decoding_permutation_group(bids, 'contrast','baseline_vs_postswap')
%
% -------------------------------------------------------------------------
% HOW THE GROUP NULL IS BUILT
% -------------------------------------------------------------------------
% Each subject contributes nPerm accuracies under shuffled labels. For one
% draw from the null of the GROUP MEAN, take one permutation at random from
% each subject and average them. Repeat nGroupPerm times.
%
% The cruder alternative is to use permutation column q from every subject
% and average, giving exactly nPerm group draws. That works, but the
% resolution of the p-value is then capped at 1/(nPerm+1) and the pairing of
% index q across subjects is arbitrary anyway. Resampling (the Stelzer et al.
% 2013 approach) uses the same information at finer resolution. Set
% 'groupNull' to 'columnwise' for the cruder version.
%
% p_unc = (1 + #{groupNull >= observed}) / (1 + nGroupPerm)
%
% FWE OVER ROIs uses the max statistic: for each group draw, take the
% largest accuracy across ROIs, and compare each ROI's observed value to
% that distribution. With two ROIs this costs little and removes the need to
% correct afterwards.
%
% -------------------------------------------------------------------------
% WHAT TO CHECK IN THE OUTPUT
% -------------------------------------------------------------------------
% The group null mean should sit at chance. If it does not, the per-subject
% shuffling was not destroying the association and nothing below is valid.
%
% If DG_L and DG_R come out numerically identical, they are the same mask:
% roiSpec defines DG_R with the DG_L file. The script checks and says so.
%
% OPTIONS
%   'contrast'   'baseline_vs_swap' (default) | 'baseline_vs_postswap'
%   'inDir'      default derivatives/roi_decoding_perm
%   'groupNull'  'resample' (default) | 'columnwise'
%   'nGroupPerm' draws when resampling            (default 10000)
%   'chance'     default 50
%   'exclude'    subject labels to drop
%   'alpha'      default 0.05
%   'seed'       default 1
%   'verbose'    default true
%
% Daniel Janko, 2026

%% ── Options ──────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'bidsPath');
addParameter(p, 'contrast',   'baseline_vs_swap', ...
    @(x) any(strcmpi(x,{'baseline_vs_swap','baseline_vs_postswap'})));
addParameter(p, 'inDir',      '',   @(x) ischar(x)||isstring(x));
addParameter(p, 'outputDir',  '',   @(x) ischar(x)||isstring(x));
addParameter(p, 'groupNull',  'resample', ...
    @(x) any(strcmpi(x,{'resample','columnwise'})));
addParameter(p, 'nGroupPerm', 10000, @(x) isnumeric(x)&&isscalar(x)&&x>=999);
addParameter(p, 'chance',     50,   @isnumeric);
addParameter(p, 'exclude',    {},   @iscell);
addParameter(p, 'alpha',      0.05, @isnumeric);
addParameter(p, 'seed',       1,    @isnumeric);
addParameter(p, 'verbose',    true, @islogical);
parse(p, bidsPath, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);
switch lower(opt.contrast)
    case 'baseline_vs_swap',     tag = 'basevsswap';
    case 'baseline_vs_postswap', tag = 'basevspost';
end
inDir = char(opt.inDir);
if isempty(inDir); inDir = fullfile(bidsPath,'derivatives','roi_decoding_perm'); end
outputDir = char(opt.outputDir);
if isempty(outputDir); outputDir = fullfile(inDir,'group'); end
if ~exist(outputDir,'dir'); mkdir(outputDir); end

excl = cellfun(@(s) tern(startsWith(s,'sub-'), s, ['sub-' s]), ...
               opt.exclude, 'UniformOutput', false);

%% ── Gather ───────────────────────────────────────────────────────────────
fname = sprintf('roi_decoding_perm_%s.mat', tag);
hits  = dir(fullfile(inDir,'sub-*', fname));
assert(~isempty(hits), ...
    ['No %s found under %s. Run roi_decoding_permutation per subject ' ...
     'first.'], fname, inDir);

subs = {}; roiLabels = {}; OBS = []; NUL = []; nPerm = []; scheme = '';
for h = 1:numel(hits)
    [~, s] = fileparts(hits(h).folder);
    if any(strcmp(excl, s)); continue; end
    S = load(fullfile(hits(h).folder, hits(h).name), 'results');
    R = S.results;

    if isempty(roiLabels)
        roiLabels = R.roiLabels(:)'; nPerm = R.nPerm; scheme = R.permScheme;
    else
        if ~isequal(R.roiLabels(:)', roiLabels)
            warning('%s has a different ROI set; excluded.', s); continue;
        end
        if R.nPerm ~= nPerm
            warning('%s has nPerm = %d, expected %d; excluded.', s, R.nPerm, nPerm);
            continue;
        end
        if ~strcmp(R.permScheme, scheme)
            warning('%s used permScheme ''%s'', expected ''%s''; excluded.', ...
                s, R.permScheme, scheme); continue;
        end
    end

    subs{end+1} = s;                            %#ok<AGROW>
    OBS(end+1,:) = R.obsAcc(:)';                %#ok<AGROW>
    NUL(end+1,:,:) = R.nullAcc;                 %#ok<AGROW>
end
nSub = numel(subs); nROI = numel(roiLabels);
assert(nSub >= 3, 'Only %d subject(s) after exclusions.', nSub);

if opt.verbose
    fprintf('\n=== group permutation test (%s) ===\n', tag);
    fprintf('subjects %d | ROIs %d | nPerm per subject %d | scheme %s\n', ...
        nSub, nROI, nPerm, scheme);
    fprintf('group null: %s', lower(opt.groupNull));
    if strcmpi(opt.groupNull,'resample')
        fprintf(' (%d draws)', opt.nGroupPerm);
    else
        fprintf(' (%d draws, one per permutation column)', nPerm);
    end
    fprintf('\n');
end

% Two ROIs resolving to one mask give identical numbers in every subject.
for a = 1:nROI-1
    for b = a+1:nROI
        if max(abs(OBS(:,a) - OBS(:,b))) < 1e-12
            warning(['%s and %s are IDENTICAL in every subject - they ' ...
                'resolve to the same mask file. roiSpec defines DG_R with ' ...
                'the DG_L mask.'], roiLabels{a}, roiLabels{b});
        end
    end
end

%% ── Observed group means ─────────────────────────────────────────────────
obsMean = mean(OBS, 1, 'omitnan');
obsSem  = std(OBS, 0, 1, 'omitnan') ./ sqrt(sum(~isnan(OBS),1));

%% ── Group null ───────────────────────────────────────────────────────────
rng(opt.seed, 'twister');
if strcmpi(opt.groupNull,'resample')
    nDraw = opt.nGroupPerm;
    gNull = nan(nDraw, nROI);
    for d = 1:nDraw
        idx = randi(nPerm, nSub, 1);            % one permutation per subject
        for r = 1:nROI
            v = nan(nSub,1);
            for s = 1:nSub; v(s) = NUL(s, r, idx(s)); end
            gNull(d, r) = mean(v, 'omitnan');
        end
    end
else
    nDraw = nPerm;
    gNull = squeeze(mean(NUL, 1, 'omitnan'))';   % [nPerm x nROI]
end

pUnc = nan(1,nROI);
for r = 1:nROI
    pUnc(r) = (1 + sum(gNull(:,r) >= obsMean(r))) / (1 + nDraw);
end

% FWE across ROIs: max statistic over the null draws.
maxNull = max(gNull, [], 2);
pFWE = nan(1,nROI);
for r = 1:nROI
    pFWE(r) = (1 + sum(maxNull >= obsMean(r))) / (1 + nDraw);
end

%% ── Per-subject summary ──────────────────────────────────────────────────
pSub = nan(nSub, nROI);
for s = 1:nSub
    for r = 1:nROI
        nv = squeeze(NUL(s,r,:));
        pSub(s,r) = (1 + sum(nv >= OBS(s,r))) / (1 + nPerm);
    end
end

%% ── Report ───────────────────────────────────────────────────────────────
nullMean = mean(gNull, 1, 'omitnan');
if opt.verbose
    fprintf('\n%-10s %9s %8s %11s %10s %10s %9s %9s\n', ...
        'ROI','observed','SEM','null mean','null 95th','p_unc','p_FWE','n sig');
    for r = 1:nROI
        fprintf('%-10s %8.2f%% %8.3f %10.2f%% %9.2f%% %10.4f %9.4f %5d/%d\n', ...
            roiLabels{r}, obsMean(r), obsSem(r), nullMean(r), ...
            prctile(gNull(:,r), 95), pUnc(r), pFWE(r), ...
            sum(pSub(:,r) < opt.alpha), nSub);
    end
    fprintf(['\nn sig = subjects whose own permutation p is below %.2f. ' ...
             'That is descriptive;\nthe group claim rests on p_FWE.\n'], opt.alpha);

    drift = abs(nullMean - opt.chance);
    if any(drift > 1)
        fprintf(2, ['\nWARNING: the group null mean is %.2f%% rather than ' ...
            '%.0f%%. The per-subject\nshuffling is not destroying the ' ...
            'association as it should - check permScheme\nand the per-run ' ...
            'class balance before reading any p-value here.\n'], ...
            max(nullMean), opt.chance);
    else
        fprintf('Group null sits at chance (%.2f%%), as it should.\n', mean(nullMean));
    end
    fprintf('smallest attainable p = %.2g\n', 1/(nDraw+1));
end

%% ── Figure ───────────────────────────────────────────────────────────────
% Plain histogram of the group null with the observed value marked, as in the
% first version. Kept from the shaded-tail attempt: the ROI name is escaped
% for the TeX interpreter, and a p at the floor prints as "<" rather than as
% an exact value it cannot support.
try
    C_HIST = [0.42 0.60 0.72];      % null distribution
    C_OBS  = [0.90 0.42 0.07];      % observed group mean
    C_P95  = [0.30 0.33 0.38];      % 95th percentile of the null
    C_CHA  = [0.55 0.55 0.58];      % chance

    f = figure('Visible','off','Color','w','Units','centimeters', ...
               'Position',[1 1 7.6*nROI + 1 7.6]);
    tl = tiledlayout(f, 1, nROI, 'Padding','compact','TileSpacing','compact');

    for r = 1:nROI
        ax = nexttile(tl); hold(ax,'on');

        histogram(ax, gNull(:,r), 60, 'FaceColor', C_HIST, ...
                  'EdgeColor','none', 'FaceAlpha', 0.85, ...
                  'Normalization','probability');

        xline(ax, prctile(gNull(:,r), 95), ':',  'Color', C_P95, 'LineWidth', 1.0);
        xline(ax, opt.chance,               '--','Color', C_CHA, 'LineWidth', 0.9);
        xline(ax, obsMean(r),               '-', 'Color', C_OBS, 'LineWidth', 1.8);

        % Axis labels removed on request. Tick values are kept, so the
        % panels still carry a scale. The x axis is group mean balanced
        % accuracy in percent; nothing on the figure says so any more.

        % Panel titles removed on request, so nothing on the figure now
        % identifies which ROI a panel is or what its p-value was. Panels are
        % in the order of results.roiLabels, and p_FWE is in the printed
        % table and the CSV.
        set(ax, 'FontSize', 7, 'Box','off', 'TickDir','out');
    end

    for ext = ["png","svg"]
        fn = fullfile(outputDir, sprintf('roi_decoding_perm_group_%s.%s', tag, ext));
        if exist('exportgraphics','file')==2
            if ext=="png"; exportgraphics(f,fn,'Resolution',600);
            else;          exportgraphics(f,fn,'ContentType','vector'); end
        else
            if ext=="png"; print(f,fn,'-dpng','-r600'); else; print(f,fn,'-dsvg'); end
        end
    end
    close(f);
catch ME
    warning('Figure failed: %s', ME.message);
end

%% ── Save ─────────────────────────────────────────────────────────────────
group = struct();
group.subs       = subs;
group.roiLabels  = roiLabels;
group.obs        = OBS;
group.obsMean    = obsMean;
group.obsSem     = obsSem;
group.groupNull  = gNull;
group.nullMean   = nullMean;
group.p_unc      = pUnc;
group.p_FWE      = pFWE;
group.p_subject  = pSub;
group.nPerm      = nPerm;
group.nDraw      = nDraw;
group.permScheme = scheme;
group.contrast   = lower(opt.contrast);
group.chance     = opt.chance;
group.opts       = opt;
save(fullfile(outputDir, sprintf('roi_decoding_perm_group_%s.mat', tag)), ...
     'group', '-v7.3');

T = table(roiLabels(:), obsMean(:), obsSem(:), nullMean(:), ...
          prctile(gNull,95)', pUnc(:), pFWE(:), ...
          arrayfun(@(r) sum(pSub(:,r) < opt.alpha), (1:nROI)'), ...
    'VariableNames', {'roi','obs_acc','sem','null_mean','null_p95', ...
                      'p_unc','p_fwe','n_subjects_sig'});
csvFile = fullfile(outputDir, sprintf('roi_decoding_perm_group_%s.csv', tag));
writetable(T, csvFile);
if opt.verbose; fprintf('\nSaved: %s\n', csvFile); end
end


%% =========================================================================
function o = tern(c,a,b)
if c; o = a; else; o = b; end
end

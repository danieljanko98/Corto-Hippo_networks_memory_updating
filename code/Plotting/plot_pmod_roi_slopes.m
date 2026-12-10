function T = plot_pmod_roi_slopes(bidsPath, varargin)
% PLOT_PMOD_ROI_SLOPES  Publication figure of per-subject parametric slopes
% within user-defined ROIs.
%
% Each subject contributes ONE number per ROI: the contrast value of the
% parametric regressor, i.e. the slope relating BOLD to the modulator. The
% figure shows the distribution of those slopes across subjects, per ROI, with
% the group mean and SEM. That is precisely the quantity the GLM estimated -
% nothing is re-fitted and no binning is imposed.
%
% Default contrast is UPDATE_postsearch_pmod_gt_baseline from the pm_postswap
% analysis, whose modulator is PostSwapSearchTime = RT(t+1) +
% selection_time(t+1): the total search time on the trial FOLLOWING the swap.
% A positive value means BOLD rises as the following trial's search takes
% longer.
%
% WHICH CONTRAST TO PLOT
% pm_postswap also defines UPDATE_postsearch_pmod_gt_NOUPDATE_base, which
% weights the UPDATE modulation columns against the NOUPDATE BASE columns.
% Those are different quantities - a slope (BOLD per second of search time)
% minus an amplitude (BOLD level for a condition) - so the difference has no
% clean interpretation, and a large positive value can be produced entirely
% by NOUPDATE deactivation with no modulation whatsoever. Plot the modulation
% against zero instead, which is what this script defaults to.
%
% -------------------------------------------------------------------------
% CIRCULARITY - READ BEFORE REPORTING ANYTHING FROM THIS FIGURE
% -------------------------------------------------------------------------
% When the ROIs are peak clusters taken from the second level of this same
% contrast, the extracted values are NOT independent of the effect being
% shown. They were selected for being large, so their mean is biased away
% from zero, and a t-test on them is guaranteed to be significant regardless
% of whether the effect is real. This is double dipping.
%
% With 'roiSource' set to 'dependent' (the default, because that is the
% common case) the script therefore:
%   - prints the group statistics marked as BIASED, for the log only
%   - draws NO significance markers, stars or p-values on the figure
%   - writes a caption line stating the ROIs were selected from this contrast
%
% Such a figure is legitimate as an ILLUSTRATION of an effect established by
% the whole-brain second level. The inferential claim must come from that
% corrected whole-brain result, cited in the caption. The figure shows what
% the effect looks like; it is not evidence that the effect exists.
%
% Set 'roiSource' to 'independent' only for anatomical ROIs, atlas parcels, or
% clusters from a genuinely different contrast; statistics are then reported
% normally.
%
% USAGE
%   T = plot_pmod_roi_slopes(bids, ...
%         'maskDir', '/data/.../derivatives/masks/native/SUB/feedback/PostSwap', ...
%         'roiSource', 'dependent');
%
% Optional name-value pairs
%   'analysis'   first-level folder name           ('pm_postswap')
%   'contrast'   contrast name, matched exactly    ('UPDATE_postsearch_pmod_gt_NOUPDATE_base')
%   'maskDir'    folder of .nii masks; SUB is replaced by the subject label
%   'roiInclude' mask base names to keep; {} = all ({})
%   'roiLabels'  display names, same order as roiInclude ({})
%   'image'      'con' (native masks) | 'wcon' (MNI masks)   ('con')
%   'roiSource'  'dependent' | 'independent'       ('dependent')
%   'reslice'    allow nearest-neighbour mask resampling     (false)
%   'outputDir'  where the figure and table go     (derivatives/figures/pmod_slopes)
%
% Daniel Janko, 2026

%% ── Dependencies ─────────────────────────────────────────────────────────
% extract_contrast_values lives in scripts/roi_extraction, a sibling of this
% folder. Added relative to this file rather than assumed to be on the path,
% so the script works from any working directory.
if isempty(which('extract_contrast_values'))
    thisDir   = fileparts(mfilename('fullpath'));
    scriptsRoot = fileparts(thisDir);
    addpath(fullfile(scriptsRoot, 'roi_extraction'));
    if isempty(which('extract_contrast_values'))
        error(['extract_contrast_values.m not found. Expected it in\n  %s\n' ...
               'Add the scripts folder to the path, or run from the ' ...
               'project root.'], fullfile(scriptsRoot, 'roi_extraction'));
    end
end

%% ── Config ───────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'bidsPath',   @(x) ischar(x)||isstring(x));
addParameter(p, 'analysis',   'pm_postswap', @(x) ischar(x)||isstring(x));
% Default is the modulation tested against zero. The alternative in this
% analysis, UPDATE_postsearch_pmod_gt_NOUPDATE_base, weights the UPDATE pmod
% columns against the NOUPDATE BASE columns - a slope minus an amplitude.
% Those are different quantities, so a large value there can come entirely
% from NOUPDATE deactivation with no modulation at all. Not a default.
addParameter(p, 'contrast',   'UPDATE_postsearch_pmod_gt_baseline', ...
                                             @(x) ischar(x)||isstring(x));
addParameter(p, 'maskDir',    '',   @(x) ischar(x)||isstring(x));
addParameter(p, 'roiInclude', {},   @iscell);
addParameter(p, 'roiLabels',  {},   @iscell);
addParameter(p, 'image',      'con',@(x) any(strcmpi(x,{'con','wcon'})));
addParameter(p, 'roiSource',  'dependent', ...
                              @(x) any(strcmpi(x,{'dependent','independent'})));
addParameter(p, 'reslice',    false,@islogical);
% Decomposition mode: pull the four pm_postswap contrasts that share terms and
% show how much of UPDATE_postsearch_pmod_gt_NOUPDATE_base is modulation and
% how much is the NOUPDATE baseline term. Answers the question empirically
% rather than by algebra.
addParameter(p, 'decompose',  false,@islogical);
% Scatter mode: one point per UPDATE trial, x = the next trial's timing,
% y = that trial's single-trial beta. Needs single-trial betas for the ROIs
% (see extract_roi_betas_from_wholebrain.m), not just contrast images.
addParameter(p, 'scatter',    false,@islogical);
addParameter(p, 'modulator',  'search', ...
                              @(x) any(strcmpi(x,{'search','selection','rt'})));
addParameter(p, 'betaFiles',  {'roi_singletrial_pm.mat','roi_betas.mat'}, @iscell);
addParameter(p, 'trimPct',    1,    @isnumeric);   % trim x tail per subject
addParameter(p, 'outputDir',  '',   @(x) ischar(x)||isstring(x));
parse(p, bidsPath, varargin{:});
opt = p.Results;

bidsPath  = char(opt.bidsPath);
aType     = char(opt.analysis);
cName     = char(opt.contrast);
roiSource = lower(char(opt.roiSource));
isCircular = strcmp(roiSource, 'dependent');

outputDir = char(opt.outputDir);
if isempty(outputDir)
    outputDir = fullfile(bidsPath, 'derivatives', 'figures', 'pmod_slopes');
end
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

fprintf('=== Parametric slopes by ROI ===\n');
fprintf('Analysis : %s\n', aType);
fprintf('Contrast : %s\n', cName);
fprintf('Image    : %s_*.nii\n', char(opt.image));
fprintf('ROI source: %s\n\n', roiSource);

if isCircular
    fprintf(['*** ROIs were selected from this contrast. The values below are ' ...
             'BIASED.\n*** No inferential statistic from this figure may be ' ...
             'reported. Cite the\n*** corrected whole-brain second level ' ...
             'instead; this figure illustrates it.\n\n']);
end

%% ── Scatter mode ─────────────────────────────────────────────────────────
% Trial-level scatter of UPDATE activity against the next trial's timing,
% i.e. the raw data behind the pmod slope. Delegates to the dedicated script
% so there is one implementation of the within-subject centring.
if opt.scatter
    T = scatter_next_timing(bidsPath, opt, outputDir);
    return;
end

%% ── Decomposition mode ───────────────────────────────────────────────────
if opt.decompose
    T = decompose_postswap(bidsPath, opt, outputDir);
    return;
end

%% ── Extract one value per subject per ROI ────────────────────────────────
% extract_contrast_values resolves the contrast BY NAME per subject and
% refuses to proceed on a mask/image grid mismatch, so neither the contrast
% index nor the space is assumed here.
assert(~isempty(char(opt.maskDir)), 'Specify ''maskDir''.');

T = extract_contrast_values(bidsPath, aType, ...
        'contrasts',  {cName}, ...
        'image',      char(opt.image), ...
        'maskDir',    char(opt.maskDir), ...
        'roiInclude', opt.roiInclude, ...
        'reslice',    opt.reslice, ...
        'outFile',    fullfile(outputDir, 'pmod_slope_values.xlsx'));

assert(~isempty(T), 'No values extracted - check maskDir and the contrast name.');
T = T(strcmp(T.contrast, cName), :);
assert(~isempty(T), 'Contrast "%s" not found in any subject''s SPM.mat.', cName);

%% ── Reshape to subjects x ROIs ───────────────────────────────────────────
if isempty(opt.roiInclude)
    roiNames = unique(T.ROI, 'stable');
else
    roiNames = opt.roiInclude(:);
    roiNames = roiNames(ismember(roiNames, unique(T.ROI)));
end
nROI = numel(roiNames);
assert(nROI > 0, 'None of the requested ROIs were found.');

subs  = unique(T.participant, 'stable');
nSubs = numel(subs);
Y = nan(nSubs, nROI);
for r = 1:nROI
    for s = 1:nSubs
        hit = strcmp(T.ROI, roiNames{r}) & strcmp(T.participant, subs{s});
        if any(hit); Y(s,r) = T.value(find(hit,1)); end
    end
end

% Display labels
if isempty(opt.roiLabels)
    labels = strrep(roiNames, '_', ' ');
else
    assert(numel(opt.roiLabels) == nROI, ...
        'roiLabels has %d entries but %d ROIs are plotted.', ...
        numel(opt.roiLabels), nROI);
    labels = opt.roiLabels(:);
end

%% ── Group statistics ─────────────────────────────────────────────────────
fprintf('\n--- Slopes by ROI ---\n');
if isCircular
    fprintf('%-26s %6s %9s %9s %9s   %s\n', ...
        'ROI','n','mean','SEM','t','(BIASED - do not report)');
else
    fprintf('%-26s %6s %9s %9s %9s %9s\n','ROI','n','mean','SEM','t','p');
end

stats = nan(nROI, 4);   % n, mean, sem, t
pvals = nan(nROI, 1);
for r = 1:nROI
    v = Y(~isnan(Y(:,r)), r);
    n = numel(v);
    if n < 3
        fprintf('%-26s %6d   too few subjects\n', labels{r}, n); continue;
    end
    m = mean(v); sem = std(v)/sqrt(n);
    t = m / sem;
    stats(r,:) = [n m sem t];
    if isCircular
        fprintf('%-26s %6d %+9.4f %9.4f %+9.2f\n', labels{r}, n, m, sem, t);
    else
        pv = 2*(1 - tcdf_local(abs(t), n-1));
        pvals(r) = pv;
        fprintf('%-26s %6d %+9.4f %9.4f %+9.2f %9.4f\n', labels{r}, n, m, sem, t, pv);
    end
end

if ~isCircular && nROI > 1
    ok = ~isnan(pvals);
    q = nan(size(pvals));
    q(ok) = bh_fdr(pvals(ok));
    fprintf('\nFDR across the %d ROIs tested:\n', sum(ok));
    for r = find(ok)'
        fprintf('  %-26s p=%.4f  q=%.4f\n', labels{r}, pvals(r), q(r));
    end
end

%% ── Figure, house style ──────────────────────────────────────────────────
col   = [0.20 0.45 0.75];
width = max(9, 3.2 + 1.9*nROI);          % grows with ROI count
fig = figure('Visible','off','Units','centimeters','Position',[2 2 width 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.22 0.68 0.60]);
hold(ax,'on');

yline(ax, 0, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);

for r = 1:nROI
    v = Y(~isnan(Y(:,r)), r);
    if isempty(v); continue; end
    x = r + 0.16*(rand(numel(v),1)-0.5);
    scatter(ax, x, v, 25, col, 'filled', 'MarkerFaceAlpha', 0.5, ...
        'MarkerEdgeColor','none');
end
errorbar(ax, 1:nROI, stats(:,2), stats(:,3), 'ko', ...
    'LineWidth', 1.2, 'MarkerFaceColor','k', 'MarkerSize', 4, ...
    'CapSize', 5, 'LineStyle','none');

% Deliberately no stars: with ROIs selected from this contrast a significance
% marker would assert something the data cannot support.
set(ax, 'XTick', 1:nROI, 'XTickLabel', labels, 'FontSize', 9, ...
    'TickDir','out', 'Box','off');
if nROI > 3; ax.XTickLabelRotation = 30; end
xlim(ax, [0.4 nROI+0.6]);
ylabel(ax, sprintf('Slope (a.u.)'), 'FontSize', 8);
ax.YLabel.Units = 'normalized'; ax.YLabel.Position = [-0.14 0.5 0];
hold(ax,'off');

png = fullfile(outputDir, 'pmod_roi_slopes.png');
exportgraphics(fig, png, 'Resolution', 1200, 'BackgroundColor','white');
close(fig);

%% ── Caption ──────────────────────────────────────────────────────────────
capFile = fullfile(outputDir, 'figure_caption.txt');
fid = fopen(capFile, 'w');
fprintf(fid, ['Parametric modulation of BOLD by search time on the trial ' ...
    'following a swap.\nEach point is one participant''s slope for the ' ...
    '%s\ncontrast (modulator: response time plus selection time on the ' ...
    'following\ntrial). Black markers show the group mean +/- SEM; the ' ...
    'dotted line marks zero.\n'], strrep(cName, '_', '\_'));
if isCircular
    fprintf(fid, ['\nRegions of interest were defined from the peak clusters ' ...
        'of the whole-brain\nsecond level of this same contrast. The values ' ...
        'plotted are therefore not\nindependent of the effect and are shown ' ...
        'for illustration only; no statistical\ntest is performed on them. ' ...
        'Statistical inference rests on the whole-brain\nanalysis reported ' ...
        'in [Section/Table X].\n']);
else
    fprintf(fid, ['\nRegions of interest were defined independently of this ' ...
        'contrast. Group-level\ntests are one-sample t-tests against zero, ' ...
        'FDR-corrected across the %d\nregions shown.\n'], nROI);
end
fclose(fid);

fprintf('\nWritten:\n  %s\n  %s\n  %s\n', png, ...
    fullfile(outputDir,'pmod_slope_values.xlsx'), capFile);
if isCircular
    fprintf(['\nReminder: this figure illustrates the whole-brain result, it ' ...
             'does not test it.\nThe caption file already says so - keep that ' ...
             'sentence in the paper.\n']);
end
end


%% =========================================================================
function T = scatter_next_timing(bidsPath, opt, outputDir)
% Trial-level scatter: ROI activity at the swap against the NEXT trial's
% timing. One panel per ROI, one point per correct UPDATE trial.
%
% WITHIN-SUBJECT CENTRING
% The pmod beta is a within-subject slope. Pooling raw trials across people
% answers a different question, because subjects differ in both mean beta
% (gain, ROI size, tSNR) and mean timing; those differences alone can produce
% a strong pooled slope when every individual slope is zero. Both axes are
% therefore centred within subject, so the cloud shows the quantity the GLM
% estimated. Grey lines are per-subject fits; the black line is the fixed
% effect from beta ~ timing + (1 + timing | subject).
%
% Needs SINGLE-TRIAL betas, not contrast images:
%   extract_roi_betas_from_wholebrain(bids, 'maskDir', ..., ...
%       'outFile','roi_singletrial_pm.mat')

switch lower(char(opt.modulator))
    case 'search',    modLabel = 'Search time (RT + selection)'; modTag = 'search';
    case 'selection', modLabel = 'Selection time';               modTag = 'seltime';
    case 'rt',        modLabel = 'Response time';                modTag = 'rt';
end

fprintf('Scatter mode: UPDATE activity vs next-trial %s\n', lower(modLabel));
if ~strcmpi(opt.modulator, 'search')
    fprintf(['NOTE: pm_postswap modelled RT + selection time. This axis is a ' ...
             'different\n      variable, so the slope here and the GLM pmod ' ...
             'are not comparable.\n']);
end
fprintf('\n');

subDirs = dir(fullfile(bidsPath,'derivatives','roi_betas','sub-*'));
subDirs = subDirs([subDirs.isdir]);
assert(~isempty(subDirs), 'No subject folders under derivatives/roi_betas.');

% ---- Make sure single-trial betas exist for these ROIs ------------------
% A scatter needs one value per TRIAL, which contrast images cannot provide.
% Rather than fail with a prerequisite message, extract them here from the
% per-trial NIfTIs using the same maskDir already supplied.
haveAny = false;
for s = 1:numel(subDirs)
    for f = 1:numel(opt.betaFiles)
        if exist(fullfile(subDirs(s).folder, subDirs(s).name, opt.betaFiles{f}), 'file')
            haveAny = true; break;
        end
    end
    if haveAny; break; end
end
if ~haveAny
    fprintf(['No single-trial beta files found. Extracting them from the ' ...
             'LS-S whole-brain betas\nusing maskDir - this runs once, then is ' ...
             'cached.\n\n']);
    assert(~isempty(char(opt.maskDir)), ...
        'Scatter mode needs ''maskDir'' so the single-trial betas can be extracted.');
    extract_roi_betas_from_wholebrain(bidsPath, ...
        'maskDir', char(opt.maskDir), ...
        'outFile', 'roi_singletrial_pm.mat');
    fprintf('\n');
end

rows = {}; nNoFile = 0; nUsed = 0;

for s = 1:numel(subDirs)
    subLabel = subDirs(s).name;
    [series, ti] = load_fb_series(subDirs(s).folder, subLabel, opt.betaFiles);
    if isempty(series)
        fprintf('  %-12s no usable beta file\n', subLabel);
        nNoFile = nNoFile + 1; continue;
    end
    names = {series.name};

    req  = {'run','run_trial_idx','trial_type','rt','selection_time'};
    miss = req(~isfield(ti, req));
    if ~isempty(miss)
        fprintf('  %-12s trialInfo lacks %s\n', subLabel, strjoin(miss,', '));
        continue;
    end

    % Next trial = run_trial_idx + 1 within the SAME run, so a run boundary
    % cannot pair the last trial of one run with the first of the next.
    % Selection time is its own column in the cleaned trial table. (The old
    % reader put it in a field called 'steps'; trialInfo.steps is now the
    % real step count and must not be used here.)
    nT = numel(ti.run);
    nx = nan(nT,1);
    for t = 1:nT
        j = find(ti.run == ti.run(t) & ti.run_trial_idx == ti.run_trial_idx(t)+1, 1);
        if isempty(j); continue; end
        rt = ti.rt(j); st = ti.selection_time(j);
        if rt < 0; rt = NaN; end
        if st < 0; st = NaN; end
        switch lower(char(opt.modulator))
            case 'search',    v = rt + st;
            case 'selection', v = st;
            case 'rt',        v = rt;
        end
        if ~isnan(v); nx(t) = v; end
    end

    sel = strcmp(ti.trial_type(:), 'UPDATE') & ~isnan(nx);
    if isfield(ti,'accuracy'); sel = sel & ti.accuracy(:) == 1; end

    wanted = opt.roiInclude;
    if isempty(wanted); wanted = names; end

    nAdded = 0;
    for r = 1:numel(wanted)
        iR = find_roi(names, wanted{r});
        if isempty(iR); continue; end
        b  = series(iR).beta(:);
        ok = sel & ~isnan(b) & b ~= 0;
        if sum(ok) < 5; continue; end
        for k = find(ok)'
            rows(end+1,:) = {subLabel, wanted{r}, b(k), nx(k)}; %#ok<AGROW>
        end
        nAdded = nAdded + sum(ok);
    end

    if nAdded == 0
        fprintf('  %-12s no usable UPDATE trials in the requested ROIs\n', subLabel);
        fprintf('               available: %s\n', strjoin(names, ', '));
    else
        nUsed = nUsed + 1;
        fprintf('  %-12s %4d ROI-trials\n', subLabel, nAdded);
    end
end

assert(~isempty(rows), ...
    ['No trials collected. The ROIs most likely have no single-trial betas -\n' ...
     'run extract_roi_betas_from_wholebrain.m over your mask folder first.']);
fprintf('\nSubjects used %d (no beta file: %d)\n', nUsed, nNoFile);

T = cell2table(rows, 'VariableNames', {'participant','ROI','beta','timing'});

% ---- Centre within subject x ROI ---------------------------------------
T.beta_c = nan(height(T),1);
T.time_c = nan(height(T),1);
key = strcat(T.participant, '|', T.ROI);
for k = unique(key)'
    m = strcmp(key, k{1});
    x = T.timing(m);
    if opt.trimPct > 0                    % trim the long tail per subject
        m(m) = x <= prctile(x, 100 - opt.trimPct);
        x = T.timing(m);
    end
    T.beta_c(m) = T.beta(m) - mean(T.beta(m));
    T.time_c(m) = x - mean(x);
end
T = T(~isnan(T.beta_c), :);

% ---- Model and figure ---------------------------------------------------
rois = unique(T.ROI, 'stable');
if ~isempty(opt.roiInclude)
    rois = opt.roiInclude(ismember(opt.roiInclude, rois));
end
nR = numel(rois);
if isempty(opt.roiLabels); labels = strrep(rois,'_',' '); else; labels = opt.roiLabels(:); end

fprintf('\n--- Within-subject slope (seconds per unit beta) ---\n');
fprintf('%-28s %6s %7s %10s %8s %9s\n','ROI','nSubj','nTrial','slope','t','p');

col = [0.20 0.45 0.75];
fig = figure('Visible','off','Units','centimeters', ...
             'Position',[2 2 max(9, 6.2*nR) 7.5]);

for r = 1:nR
    S  = T(strcmp(T.ROI, rois{r}), :);
    ax = subplot(1, nR, r); hold(ax,'on');

    % Axes as requested: x = ROI beta, y = next-trial timing.
    scatter(ax, S.beta_c, S.time_c, 8, col, 'filled', ...
        'MarkerFaceAlpha', 0.18, 'MarkerEdgeColor','none');

    subs = unique(S.participant);
    xr = [min(S.beta_c) max(S.beta_c)];
    for q = 1:numel(subs)
        m = strcmp(S.participant, subs{q});
        if sum(m) < 5; continue; end
        plot(ax, xr, polyval(polyfit(S.beta_c(m), S.time_c(m), 1), xr), ...
            '-', 'Color', [0.6 0.6 0.6 0.35], 'LineWidth', 0.3);
    end

    % Fitted in the plotted direction (timing regressed on beta) so the line
    % matches the axes. Note this is the reverse of the GLM, which regresses
    % BOLD on the modulator; the two slopes are not the same number.
    slope = NaN; tv = NaN; pv = NaN;
    try
        lme = fitlme(S, 'time_c ~ beta_c + (1 + beta_c | participant)');
        slope = lme.Coefficients.Estimate(2);
        tv    = lme.Coefficients.tStat(2);
        pv    = lme.Coefficients.pValue(2);
        plot(ax, xr, slope*xr, 'k-', 'LineWidth', 1.6);
    catch ME
        warning('%s: LME failed (%s); OLS shown.', rois{r}, ME.message);
        bb = polyfit(S.beta_c, S.time_c, 1); slope = bb(1);
        plot(ax, xr, polyval(bb, xr), 'k--', 'LineWidth', 1.4);
    end
    fprintf('%-28s %6d %7d %+10.4f %8.2f %9.4f\n', ...
        labels{r}, numel(subs), height(S), slope, tv, pv);

    yline(ax, 0, ':', 'Color', [0.7 0.7 0.7]);
    xline(ax, 0, ':', 'Color', [0.7 0.7 0.7]);
    set(ax,'FontSize',8,'TickDir','out','Box','off');
    xlabel(ax, 'ROI beta (centred)', 'FontSize',8);
    if r == 1
        ylabel(ax, sprintf('%s, next trial\n(centred, s)', modLabel), 'FontSize',8);
    end
    title(ax, labels{r}, 'FontSize',8, 'FontWeight','normal');
    hold(ax,'off');
end

png = fullfile(outputDir, sprintf('roi_activity_vs_next_%s.png', modTag));
exportgraphics(fig, png, 'Resolution', 1200, 'BackgroundColor','white');
close(fig);

xls = fullfile(outputDir, sprintf('roi_activity_vs_next_%s.xlsx', modTag));
if exist(xls,'file'); delete(xls); end
writetable(T, xls, 'Sheet','Trials');

fprintf('\nWritten:\n  %s\n  %s\n', png, xls);
fprintf(['\nAxes are centred within subject, so the cloud is the ' ...
         'within-person\nrelationship, not between-person differences in ' ...
         'mean activity or timing.\n']);
end

%% =========================================================================
function [series, ti] = load_fb_series(parentDir, subLabel, betaFiles)
% Feedback-locked single-trial betas: pm_postswap models UPDATE at flip_time.
series = struct('name', {}, 'beta', {}); ti = [];
for f = 1:numel(betaFiles)
    bf = fullfile(parentDir, subLabel, betaFiles{f});
    if ~exist(bf,'file'); continue; end
    M = load(bf);
    if isfield(M,'result') && isfield(M.result,'betaFB')
        R = M.result;
        if isempty(ti); ti = R.trialInfo; end
        for r = 1:numel(R.roiNames)
            series(end+1) = struct('name', R.roiNames{r}, ...
                                   'beta', R.betaFB(r,:)); %#ok<AGROW>
        end
    elseif isfield(M,'roi_betas')
        rb = M.roi_betas;
        if isempty(ti); ti = rb.trialInfo; end
        flds = rb.field_names(:)';
        for r = 1:numel(flds)
            if ~isfield(rb, flds{r}); continue; end
            if ~isfield(rb.(flds{r}), 'feedback'); continue; end
            series(end+1) = struct('name', flds{r}, ...
                'beta', mean(double(rb.(flds{r}).feedback),1,'omitnan')); %#ok<AGROW>
        end
    end
end
end

%% =========================================================================
function idx = find_roi(names, want)
idx = find(strcmpi(names, want), 1);
if isempty(idx)
    hit = find(contains(lower(names), lower(want)), 1);
    if ~isempty(hit); idx = hit; end
end
end

%% =========================================================================
function T = decompose_postswap(bidsPath, opt, outputDir)
% Splits UPDATE_postsearch_pmod_gt_NOUPDATE_base into its two terms.
%
%   MIXED = UPDATE_postsearch_pmod_gt_NOUPDATE_base   = b_up_pmod - b_no_base
%   PMOD  = UPDATE_postsearch_pmod_gt_baseline        = b_up_pmod
%   A     = UPDATE_postsearch_base_gt_baseline        = b_up_base
%   B     = UPDATE_postsearch_base_gt_NOUPDATE_base   = b_up_base - b_no_base
%
% b_no_base is not a contrast in the GLM but is recoverable as A - B. The
% identity MIXED == PMOD - (A - B) must hold exactly per subject per ROI; the
% residual is printed as an arithmetic check. A non-zero residual means one of
% the contrast vectors is not what its name implies, which would invalidate
% the decomposition rather than confirm it.

CN = {'UPDATE_postsearch_pmod_gt_NOUPDATE_base', ...
      'UPDATE_postsearch_pmod_gt_baseline', ...
      'UPDATE_postsearch_base_gt_baseline', ...
      'UPDATE_postsearch_base_gt_NOUPDATE_base'};

fprintf('Decomposition mode: extracting %d contrasts.\n\n', numel(CN));

R = extract_contrast_values(bidsPath, char(opt.analysis), ...
        'contrasts',  CN, ...
        'image',      char(opt.image), ...
        'maskDir',    char(opt.maskDir), ...
        'roiInclude', opt.roiInclude, ...
        'reslice',    opt.reslice, ...
        'outFile',    fullfile(outputDir, 'pmod_decomposition_raw.xlsx'));
assert(~isempty(R), 'No values extracted.');

have = unique(R.contrast);
missing = CN(~ismember(CN, have));
if ~isempty(missing)
    error(['These contrasts are absent from the first level:\n  %s\n' ...
           'The decomposition needs all four. Re-run ' ...
           'glm_firstlevel_parametric.m for %s.'], ...
           strjoin(missing, '\n  '), char(opt.analysis));
end

rois = unique(R.ROI, 'stable');
if ~isempty(opt.roiInclude)
    rois = opt.roiInclude(ismember(opt.roiInclude, rois));
end
subs = unique(R.participant, 'stable');

get = @(c, roi, sub) pick(R, c, roi, sub);

rows = {};
for r = 1:numel(rois)
    for s = 1:numel(subs)
        mixed = get(CN{1}, rois{r}, subs{s});
        pmod  = get(CN{2}, rois{r}, subs{s});
        A     = get(CN{3}, rois{r}, subs{s});
        B     = get(CN{4}, rois{r}, subs{s});
        if any(isnan([mixed pmod A B])); continue; end
        noBase = A - B;
        rows(end+1,:) = {subs{s}, rois{r}, mixed, pmod, noBase, ...
                         mixed - (pmod - noBase)}; %#ok<AGROW>
    end
end
assert(~isempty(rows), 'No subject had all four contrasts in any ROI.');

T = cell2table(rows, 'VariableNames', ...
    {'participant','ROI','mixed','pmod','noupdate_base','residual'});

%% ── Report ───────────────────────────────────────────────────────────────
fprintf('\n--- Decomposition of UPDATE_postsearch_pmod_gt_NOUPDATE_base ---\n');
fprintf(['Group means. MIXED should equal PMOD minus NOUPDATE_base;\n' ...
         'the residual column is the arithmetic check.\n\n']);
fprintf('%-26s %5s %9s %9s %9s %10s %9s\n', ...
    'ROI','n','MIXED','PMOD','NOUP_base','resid','PMOD share');

for r = 1:numel(rois)
    S = T(strcmp(T.ROI, rois{r}), :);
    if isempty(S); continue; end
    mMix = mean(S.mixed); mPm = mean(S.pmod); mNo = mean(S.noupdate_base);
    mRes = mean(abs(S.residual));
    share = abs(mPm) / (abs(mPm) + abs(mNo));
    fprintf('%-26s %5d %+9.4f %+9.4f %+9.4f %10.2e %8.1f%%\n', ...
        strrep(rois{r},'_',' '), height(S), mMix, mPm, mNo, mRes, 100*share);
end

resAll = max(abs(T.residual));
fprintf('\nLargest residual across all subjects and ROIs: %.3e\n', resAll);
if resAll > 1e-6
    fprintf(['WARNING: the identity does not hold. One of these contrasts is ' ...
             'not what its\nname implies, so the decomposition below cannot be ' ...
             'trusted - inspect the\ncontrast vectors in SPM.xCon before ' ...
             'drawing any conclusion.\n']);
else
    fprintf('Identity holds exactly, so the split is arithmetically valid.\n');
end

fprintf(['\nPMOD share is the fraction of the mixed contrast attributable to\n' ...
         'search-time modulation. A low share means the significant voxels in\n' ...
         'that map reflect the NOUPDATE baseline term instead.\n']);

%% ── Figure: the three quantities side by side ────────────────────────────
nR = numel(rois);
fig = figure('Visible','off','Units','centimeters', ...
             'Position',[2 2 max(9, 5.2*nR) 8]);
cols = [0.35 0.35 0.35; 0.20 0.45 0.75; 0.85 0.45 0.20];
lbl  = {'mixed','pmod','NOUPDATE base'};
for r = 1:nR
    S = T(strcmp(T.ROI, rois{r}), :);
    if isempty(S); continue; end
    ax = subplot(1, nR, r); hold(ax,'on');
    V = [S.mixed, S.pmod, S.noupdate_base];
    for c = 1:3
        x = c + 0.16*(rand(height(S),1)-0.5);
        scatter(ax, x, V(:,c), 18, cols(c,:), 'filled', ...
            'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor','none');
    end
    errorbar(ax, 1:3, mean(V,1), std(V,0,1)./sqrt(height(S)), 'ko', ...
        'LineWidth',1.1,'MarkerFaceColor','k','MarkerSize',4, ...
        'CapSize',4,'LineStyle','none');
    yline(ax, 0, ':', 'Color',[0.6 0.6 0.6]);
    set(ax,'XTick',1:3,'XTickLabel',lbl,'FontSize',8, ...
        'TickDir','out','Box','off','XTickLabelRotation',30);
    xlim(ax,[0.4 3.6]);
    if r == 1; ylabel(ax,'Contrast value','FontSize',8); end
    title(ax, strrep(rois{r},'_',' '), 'FontSize',8,'FontWeight','normal');
    hold(ax,'off');
end
png = fullfile(outputDir, 'pmod_decomposition.png');
exportgraphics(fig, png, 'Resolution', 1200, 'BackgroundColor','white');
close(fig);

xls = fullfile(outputDir, 'pmod_decomposition.xlsx');
if exist(xls,'file'); delete(xls); end
writetable(T, xls, 'Sheet','Per_subject');
fprintf('\nWritten:\n  %s\n  %s\n', png, xls);
end

%% =========================================================================
function v = pick(R, cName, roi, sub)
m = strcmp(R.contrast, cName) & strcmp(R.ROI, roi) & strcmp(R.participant, sub);
if any(m); v = R.value(find(m,1)); else; v = NaN; end
end

%% =========================================================================
function q = bh_fdr(p)
[ps, ord] = sort(p(:));
m = numel(ps);
qs = ps .* m ./ (1:m)';
for k = m-1:-1:1; qs(k) = min(qs(k), qs(k+1)); end
q = nan(size(p));
q(ord) = min(qs, 1);
end

%% =========================================================================
function p = tcdf_local(t, df)
if exist('tcdf','file') == 2; p = tcdf(t, df); return; end
x = df / (df + t^2);
p = 1 - 0.5*betainc(x, df/2, 0.5);
if t < 0; p = 1 - p; end
end

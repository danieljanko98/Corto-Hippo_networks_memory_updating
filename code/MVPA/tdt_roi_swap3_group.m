function tdt_roi_swap3_group(bidsPath, outputDir, dirPrefix)
% TDT_ROI_SWAP3_GROUP  Group analysis for the three-class swap decoding.
%
% Loads the per-ROI results.mat files written by tdt_roi_swap3.m and tests, for
% each ROI, whether group balanced accuracy exceeds chance (33.33%).
%
% Each subject contributes ONE value per ROI: the mean balanced accuracy across
% the 100 matched-sampling iterations. The iterations are not independent
% observations — they resample the same trials — so they are averaged within
% subject and the subject is the unit of inference. The spread across
% iterations is reported separately as a stability diagnostic.
%
% Two tests are reported per ROI:
%   - one-sample t-test against chance (parametric)
%   - Wilcoxon signed-rank against chance (non-parametric, no normality
%     assumption; preferred with small N)
% Both are corrected across ROIs with Benjamini-Hochberg FDR.
%
% NOTE: no permutation null is used here. tdt_roi_swap_permutation.m builds one
% for the two-class analysis; if you want the same for three classes, the null
% must be regenerated with three shuffled labels — the two-class null is not
% valid at a different chance level.
%
% Figures:
%   1. Balanced accuracy per ROI (subject dots + mean ± SEM + chance line)
%   2. Group-mean confusion matrix per ROI
%   3. Per-class sensitivity per ROI (is POST_SWAP separable at all?)
%
% Usage:
%   tdt_roi_swap3_group('/data/projects/mega')
%   tdt_roi_swap3_group('/data/projects/mega', '/custom/output')
%
% Authors: Daniel Janko
% Date: 2026

%% ── Inputs ───────────────────────────────────────────────────────────────────
% dirPrefix selects which analysis to summarise:
%   'tdt_roi_swap3_'  three-class (default)
%   'tdt_roi_PSvNS_'  post-swap vs no-swap
%   'tdt_roi_SvNS_'   swap vs no-swap        etc.
if nargin < 3 || isempty(dirPrefix)
    dirPrefix = 'tdt_roi_swap3_';
end
PREFIX = dirPrefix;

if nargin < 2 || isempty(outputDir)
    tag = regexprep(PREFIX, '^tdt_roi_|_$', '');
    outputDir = fullfile(bidsPath, 'derivatives', ['ROI_' tag '_decoding'], 'group');
end
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

% Chance is read from the results files (they record it), with a fallback for
% older files that predate the field.
CHANCE = [];
ALPHA  = 0.05;

fprintf('=== TDT ROI swap decoding — group analysis ===\n');
fprintf('bidsPath  : %s\n', bidsPath);
fprintf('prefix    : %s\n', PREFIX);
fprintf('outputDir : %s\n\n', outputDir);

%% ── Find subjects ────────────────────────────────────────────────────────────
subDirs = dir(fullfile(bidsPath, 'derivatives', 'searchlight', 'sub-*'));
subDirs = subDirs([subDirs.isdir]);

valid = false(numel(subDirs), 1);
for i = 1:numel(subDirs)
    d = dir(fullfile(subDirs(i).folder, subDirs(i).name, [PREFIX '*']));
    valid(i) = any([d.isdir]);
end
subDirs = subDirs(valid);
if isempty(subDirs)
    error(['No %s* directories found under derivatives/searchlight/.\n' ...
           'Run tdt_roi_swap3.m first.'], PREFIX);
end

nSubs     = numel(subDirs);
subLabels = {subDirs.name};
fprintf('Found %d subjects.\n', nSubs);

%% ── Discover ROIs (union across subjects, not just the first) ────────────────
roiSet = {};
for s = 1:nSubs
    d = dir(fullfile(subDirs(s).folder, subDirs(s).name, [PREFIX '*']));
    d = d([d.isdir]);
    for k = 1:numel(d)
        suffix = strrep(d(k).name, PREFIX, '');
        roiSet{end+1} = regexprep(suffix, '_mask$', ''); %#ok<AGROW>
    end
end
roiNames = unique(roiSet, 'stable');
nROIs    = numel(roiNames);
fprintf('ROIs (%d): %s\n\n', nROIs, strjoin(roiNames, ', '));

%% ── Load ─────────────────────────────────────────────────────────────────────
balAcc     = nan(nSubs, nROIs);        % subject mean across iterations
iterSD     = nan(nSubs, nROIs);        % within-subject SD across iterations
nIterSeen  = nan(nSubs, nROIs);
classNames = {};
confAll    = [];                        % sized once the class count is known

for s = 1:nSubs
    nFound = 0;
    for r = 1:nROIs
        resFile = find_results_file(subDirs(s).folder, subDirs(s).name, PREFIX, roiNames{r});
        if isempty(resFile); continue; end

        R = load(resFile);
        if ~isfield(R, 'bal_acc_mean'); continue; end

        % Class set and chance level come from the results themselves, so the
        % same script handles two-class and three-class analyses.
        if isempty(classNames) && isfield(R, 'classNames')
            classNames = R.classNames;
            nCl        = numel(classNames);
            confAll    = nan(nCl, nCl, nSubs, nROIs);
            if isfield(R, 'chance'); CHANCE = R.chance; else; CHANCE = 100/nCl; end
            fprintf('Classes: %s | chance = %.2f%%\n\n', ...
                strjoin(classNames, ' vs '), CHANCE);
        end

        balAcc(s, r) = R.bal_acc_mean;
        if isfield(R, 'bal_acc_iter')
            iterSD(s, r)    = std(R.bal_acc_iter, 'omitnan');
            nIterSeen(s, r) = sum(~isnan(R.bal_acc_iter));
        end
        if ~isempty(confAll) && isfield(R, 'conf_mean') && ...
                isequal(size(R.conf_mean), [numel(classNames) numel(classNames)])
            confAll(:, :, s, r) = R.conf_mean;
        end
        nFound = nFound + 1;
    end
    fprintf('  %-14s  %d/%d ROIs\n', subDirs(s).name, nFound, nROIs);
end
fprintf('\n');

if all(isnan(balAcc(:)))
    error(['No results.mat files could be read under %s*.\n' ...
           'Check that tdt_roi_swap3 completed for this class set.'], PREFIX);
end
if isempty(CHANCE)
    nCl    = max(2, numel(classNames));
    CHANCE = 100 / nCl;
end

%% ── Stability diagnostic ────────────────────────────────────────────────────
mIter = mean(nIterSeen(:), 'omitnan');
mSD   = mean(iterSD(:),    'omitnan');
fprintf('Iterations per subject/ROI: %.0f (mean)\n', mIter);
fprintf('Within-subject SD across iterations: %.2f%% (mean)\n', mSD);
if mSD > 3
    warning(['Within-subject SD across iterations is %.2f%% — the matched ' ...
             'NO_SWAP draw is having a large effect. Consider more iterations.'], mSD);
end
fprintf('\n');

%% ── Statistics ───────────────────────────────────────────────────────────────
tStat = nan(nROIs, 1);  pT  = nan(nROIs, 1);
pW    = nan(nROIs, 1);  nOK = nan(nROIs, 1);
grpMean = nan(nROIs, 1); grpSEM = nan(nROIs, 1);  cohenD = nan(nROIs, 1);

for r = 1:nROIs
    x = balAcc(:, r);
    x = x(~isnan(x));
    nOK(r) = numel(x);
    if nOK(r) < 3; continue; end

    grpMean(r) = mean(x);
    grpSEM(r)  = std(x) / sqrt(nOK(r));
    cohenD(r)  = (mean(x) - CHANCE) / std(x);

    [~, p, ~, st] = ttest(x, CHANCE, 'Tail', 'right');
    tStat(r) = st.tstat;  pT(r) = p;

    pW(r) = signrank(x, CHANCE, 'tail', 'right');
end

pT_fdr = bh_fdr(pT);
pW_fdr = bh_fdr(pW);

%% ── Per-class sensitivity (diagonal of the confusion matrix) ─────────────────
nCl      = max(2, numel(classNames));
classAcc = nan(nSubs, nCl, nROIs);
if ~isempty(confAll)
    for s = 1:nSubs
        for r = 1:nROIs
            C = confAll(:, :, s, r);
            if all(isnan(C(:))); continue; end
            rowSum = sum(C, 2);
            rowSum(rowSum == 0) = NaN;
            classAcc(s, :, r) = (diag(C) ./ rowSum)' * 100;
        end
    end
end
classMean = squeeze(mean(classAcc, 1, 'omitnan'));   % [nCl × nROIs]
if nROIs == 1; classMean = classMean(:); end

%% ── Print ────────────────────────────────────────────────────────────────────
fprintf('--- Group results (chance = %.2f%%, n = %d) ---\n', CHANCE, nSubs);
fprintf('%-22s %5s %8s %7s %8s %9s %9s %6s\n', ...
    'ROI', 'n', 'mean', 'SEM', 't', 'p_FDR(t)', 'p_FDR(W)', '');
fprintf('%s\n', repmat('-', 1, 84));
for r = 1:nROIs
    if isnan(grpMean(r)); continue; end
    fprintf('%-22s %5d %8.2f %7.2f %8.2f %9.4f %9.4f %6s\n', ...
        roiNames{r}, nOK(r), grpMean(r), grpSEM(r), tStat(r), ...
        pT_fdr(r), pW_fdr(r), stars(pW_fdr(r)));
end
fprintf('\nSignificance shown for the FDR-corrected signed-rank test.\n\n');

%% ── Figure 1: accuracy per ROI ───────────────────────────────────────────────
nCols = min(nROIs, 5);
nRows = ceil(nROIs / nCols);
COL   = [0.20 0.45 0.75];

% Panel width 2.4 cm, not 4.2: each panel holds a single bar, so the wider
% version left most of the panel empty and squashed the bar into a squat
% block. Height is unchanged, so the bars read as bars rather than slabs.
PANEL_W = 2.4;
PANEL_H = 4.6;
fig1 = figure('Visible', 'off', 'Units', 'centimeters', ...
    'Position', [2 2 nCols*PANEL_W + 1 nRows*PANEL_H + 1.5]);

for r = 1:nROIs
    ax = subplot(nRows, nCols, r);
    draw_acc_panel(ax, balAcc(:, r), CHANCE, COL, roiNames{r}, 6);
end

sgtitle(sprintf('3-class swap decoding — group balanced accuracy (chance %.1f%%)', CHANCE), ...
    'FontSize', 10);
f1 = fullfile(outputDir, 'swap3_accuracy.png');
exportgraphics(fig1, f1, 'Resolution', 300, 'BackgroundColor', 'white');
close(fig1);
fprintf('Figure saved: %s\n', f1);

%% ── Figure 1b: one standalone SVG per ROI ───────────────────────────────────
% Same panel, drawn one ROI at a time, so each can be placed independently in
% a figure editor. SVG is vector: there is no pixel resolution to raise, the
% file stays sharp at any size. ContentType 'vector' is what preserves that -
% without it exportgraphics rasterises the content into the SVG and the
% result is no better than a PNG.
panelDir = fullfile(outputDir, 'panels');
if ~exist(panelDir, 'dir'); mkdir(panelDir); end

for r = 1:nROIs
    fp = figure('Visible','off', 'Units','centimeters', ...
                'Position', [2 2 PANEL_W + 1.4, PANEL_H + 1.0], ...
                'Color', 'w');
    ax = axes(fp); %#ok<LAXES>
    draw_acc_panel(ax, balAcc(:, r), CHANCE, COL, roiNames{r}, 6);

    stem = matlab.lang.makeValidName(sprintf('%s%s', PREFIX, roiNames{r}));
    fn   = fullfile(panelDir, [stem '_accuracy.svg']);
    try
        exportgraphics(fp, fn, 'ContentType', 'vector', 'BackgroundColor', 'white');
    catch
        print(fp, fn, '-dsvg', '-painters');   % -painters keeps it vector
    end
    close(fp);
end
fprintf('Per-ROI SVGs (%d): %s\n', nROIs, panelDir);

% Short axis labels, derived from the class names rather than hardcoded
clShort = cellfun(@(c) short_class(c), classNames, 'UniformOutput', false);

%% ── Figure 2: group-mean confusion matrix per ROI ────────────────────────────
if ~isempty(confAll) && ~all(isnan(confAll(:)))
    fig2 = figure('Visible', 'off', 'Units', 'centimeters', ...
        'Position', [2 2 nCols*4.0 + 1 nRows*4.2 + 1.5]);

    for r = 1:nROIs
        C = mean(confAll(:, :, :, r), 3, 'omitnan');
        subplot(nRows, nCols, r);
        if all(isnan(C(:))); axis off; continue; end

        rowSum = sum(C, 2); rowSum(rowSum == 0) = NaN;
        Cp = 100 * C ./ rowSum;

        imagesc(Cp, [0 100]); colormap(gca, flipud(gray));
        for i = 1:nCl
            for j = 1:nCl
                if isnan(Cp(i,j)); continue; end
                if Cp(i,j) > 55; tc = [1 1 1]; else; tc = [0 0 0]; end
                text(j, i, sprintf('%.0f', Cp(i,j)), 'HorizontalAlignment', 'center', ...
                    'FontSize', 6, 'Color', tc);
            end
        end
        set(gca, 'XTick', 1:nCl, 'YTick', 1:nCl, ...
            'XTickLabel', clShort, 'YTickLabel', clShort, ...
            'FontSize', 6, 'TickDir', 'out');
        title(roi_display_name(roiNames{r}), 'FontSize', 7, 'Interpreter', 'none');
        axis square;
    end

    sgtitle('Confusion matrices (row % ; rows = true, cols = predicted)', 'FontSize', 10);
    f2 = fullfile(outputDir, 'swap3_confusion.png');
    exportgraphics(fig2, f2, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig2);
    fprintf('Figure saved: %s\n', f2);
end

%% ── Figure 3: per-class sensitivity ──────────────────────────────────────────
if ~all(isnan(classMean(:)))
    fig3 = figure('Visible', 'off', 'Units', 'centimeters', ...
        'Position', [2 2 max(nROIs*1.1 + 3, 14) 8]);
    hold on;

    b = bar(classMean', 'grouped');
    cmap = [0.20 0.45 0.75; 0.85 0.55 0.20; 0.45 0.65 0.45];
    for k = 1:min(numel(b), size(cmap,1))
        b(k).FaceColor = cmap(k, :); b(k).EdgeColor = 'none';
    end

    yline(CHANCE, '--k', 'LineWidth', 1.0);

    set(gca, 'XTick', 1:nROIs, 'XTickLabel', roiNames, 'XTickLabelRotation', 45, ...
        'FontSize', 6.5, 'TickDir', 'out', 'Box', 'off');
    legend(classNames, 'FontSize', 7, 'Location', 'northoutside', ...
        'Orientation', 'horizontal', 'Box', 'off');
    title('Per-class sensitivity', 'FontSize', 10);
    hold off;

    f3 = fullfile(outputDir, 'swap3_class_sensitivity.png');
    exportgraphics(fig3, f3, 'Resolution', 300, 'BackgroundColor', 'white');
    close(fig3);
    fprintf('Figure saved: %s\n', f3);
end

%% ── Save ─────────────────────────────────────────────────────────────────────
group.roiNames   = roiNames;
group.subLabels  = subLabels;
group.classNames = classNames;
group.chance     = CHANCE;
group.balAcc     = balAcc;      % [nSubs × nROIs]
group.iterSD     = iterSD;
group.confAll    = confAll;     % [3 × 3 × nSubs × nROIs]
group.classAcc   = classAcc;    % [nSubs × 3 × nROIs]
group.grpMean    = grpMean;
group.grpSEM     = grpSEM;
group.cohenD     = cohenD;
group.tStat      = tStat;
group.pT         = pT;
group.pT_fdr     = pT_fdr;
group.pW         = pW;
group.pW_fdr     = pW_fdr;

outFile = fullfile(outputDir, 'swap3_group.mat');
save(outFile, 'group', '-v7.3');
fprintf('Saved: %s\n', outFile);

% CSV for stats software / the paper
T = table(roiNames(:), nOK, grpMean, grpSEM, cohenD, tStat, pT, pT_fdr, pW, pW_fdr, ...
    'VariableNames', {'roi','n','mean_bal_acc','sem','cohen_d','t','p_t','p_t_fdr','p_signrank','p_signrank_fdr'});
csvFile = fullfile(outputDir, 'swap3_group.csv');
writetable(T, csvFile);
fprintf('Saved: %s\n', csvFile);
fprintf('Done.\n');

end


%% =========================================================================
%  Local helpers
%% =========================================================================

function f = find_results_file(folder, subName, prefix, roiName)
% ROI directory names may embed the subject label, so try the plain name
% first and then a wildcard match.
f = '';
cand = fullfile(folder, subName, [prefix roiName '_mask'], 'results.mat');
if exist(cand, 'file'); f = cand; return; end

cand = fullfile(folder, subName, [prefix roiName], 'results.mat');
if exist(cand, 'file'); f = cand; return; end

d = dir(fullfile(folder, subName, [prefix '*' roiName '*']));
d = d([d.isdir]);
for k = 1:numel(d)
    cand = fullfile(d(k).folder, d(k).name, 'results.mat');
    if exist(cand, 'file'); f = cand; return; end
end
end


function nClip = draw_acc_panel(ax, x, CHANCE, COL, roiName, titleSize, yLim, showPoints)
% One ROI's accuracy bar. Shared by the grid figures and the per-ROI SVGs so
% they cannot drift apart.
%
%   yLim       y-axis limits
%   showPoints overlay the individual subjects
%
% Returns the number of subject points that fell outside yLim, so the caller
% can say so rather than letting them vanish.
if nargin < 7 || isempty(yLim);   yLim = [35 70]; end
if nargin < 8;                    showPoints = false; end

hold(ax, 'on');
v = ~isnan(x); n = sum(v);
nClip = 0;
if n > 0
    m  = mean(x(v));
    se = std(x(v))/sqrt(n);
    bar(ax, 1, m, 0.55, 'FaceColor', COL, 'EdgeColor', 'none');

    if showPoints
        % Points before the error bar so the bar stays readable on top.
        xs = x(v);
        jit = (rand(n,1) - 0.5) * 0.30;
        inside = xs >= yLim(1) & xs <= yLim(2);
        scatter(ax, 1 + jit(inside), xs(inside), 7, [0.25 0.25 0.28], ...
            'filled', 'MarkerFaceAlpha', 0.65, 'MarkerEdgeColor', 'none');
        % Anything off-scale is drawn as an open triangle on the border
        % rather than clipped away, so the panel never hides a subject.
        for k = find(~inside)'
            edge = yLim(1 + double(xs(k) > yLim(2)));
            mk   = '^'; if xs(k) < yLim(1); mk = 'v'; end
            plot(ax, 1 + jit(k), edge, mk, 'MarkerSize', 3.2, ...
                'MarkerEdgeColor', [0.25 0.25 0.28], 'MarkerFaceColor','none', ...
                'LineWidth', 0.5);
        end
        nClip = sum(~inside);
    end

    errorbar(ax, 1, m, se, 'k', 'LineStyle', 'none', ...
        'LineWidth', 0.8, 'CapSize', 4);
end

% The axis no longer starts at zero, so the bar's HEIGHT is not proportional
% to accuracy and must not be read that way. What the panel shows is the
% position of the bar top relative to the dotted chance line; that comparison
% is unaffected by the cropped baseline.
ylim(ax, yLim);
yline(ax, CHANCE, ':', 'Color', [0.85 0.15 0.15], 'LineWidth', 1.1);

% No significance stars and no axis labels, by request. Tick values are kept
% or the panel carries no scale at all; the y axis is balanced accuracy in
% percent, which nothing on the panel now states.
set(ax, 'XTick', [], 'FontSize', 6.5, 'TickDir', 'out', 'Box', 'off');
title(ax, roi_display_name(roiName), 'FontSize', titleSize, 'Interpreter', 'none');
xlim(ax, [0.5 1.5]);
hold(ax, 'off');
end


function q = bh_fdr(p)
% Benjamini-Hochberg FDR-adjusted p-values. NaNs are preserved and excluded
% from the ranking.
q = nan(size(p));
ok = ~isnan(p);
pv = p(ok);
m  = numel(pv);
if m == 0; return; end

[ps, idx] = sort(pv(:));
qs = ps .* m ./ (1:m)';
qs = min(1, flipud(cummin(flipud(qs))));   % enforce monotonicity

qv = nan(m, 1);
qv(idx) = qs;
q(ok) = qv;
end


function s = short_class(name)
switch upper(name)
    case 'SWAP';      s = 'S';
    case 'POST_SWAP'; s = 'PS';
    case 'NO_SWAP';   s = 'NS';
    otherwise;        s = name(1:min(3, numel(name)));
end
end


function s = stars(p)
if isnan(p);       s = '';
elseif p < 0.001;  s = '***';
elseif p < 0.01;   s = '**';
elseif p < 0.05;   s = '*';
else;              s = '';
end
end


function name = roi_display_name(abbr)
subfield_map = { ...
    'CA1',  'CA1'; ...
    'CA2',  'CA2'; ...
    'CA3',  'CA3'; ...
    'DG',   'Dentate Gyrus'; ...
    'Sub',  'Subiculum'; ...
    'ErC',  'Entorhinal Cortex'; ...
    'PhC',  'Parahippocampal Cortex'; ...
    'Tail', 'Hippocampal Tail'; ...
};
tok = abbr;
if startsWith(tok,'r'); tok = tok(2:end); end
hemi = '';
if endsWith(tok,'_L');     hemi = 'Left ';  tok = tok(1:end-2);
elseif endsWith(tok,'_R'); hemi = 'Right '; tok = tok(1:end-2);
end
full = tok;
for k = 1:size(subfield_map,1)
    if strcmp(tok, subfield_map{k,1}); full = subfield_map{k,2}; break; end
end
name = [hemi full];
end

function T = plot_betaseries_pair(bidsPath, roiA, roiB, condA, condB, varargin)
% PLOT_BETASERIES_PAIR  Plot one ROI pair for one contrast, significant or not.
%
% Computes via run_betaseries_roi_connectivity with the pair and contrast
% restricted, so the beta loading, within-run demeaning and trial filtering
% are the same code as the group analysis, then draws two figures:
%
%   <ROI_A>__<ROI_B>__<condA>_minus_<condB>_difference.png
%       per-subject difference in Fisher z, mean +/- SEM, zero line
%   <ROI_A>__<ROI_B>__<condA>_minus_<condB>_conditions.png
%       each condition separately, subjects joined by a line
%
% The second one matters: a difference between z = +0.02 and z = -0.05 is a
% different claim from one between +0.35 and +0.28, and the difference plot
% alone cannot tell them apart.
%
% STATISTICS SHOWN ARE UNCORRECTED. Only one test is run here, so there is
% nothing to correct across - but that also means the p-value ignores every
% other pair you looked at. If the pair was chosen because it stood out in the
% full analysis, quote the corrected value from that analysis instead.
%
% USAGE
%   plot_betaseries_pair(bids, 'CA1_R_mask', 'cluster_17_MNI_mask', ...
%                        'UPDATE', 'NOUPDATE')
%
% Daniel Janko, 2026

%% =========================================================================
%  MASK FOLDERS
%  Default when 'maskDirs' is not passed: the hippocampal subfields only. The
%  pipeline passes the ROI set from mega_config.m. SUB is replaced by each
%  subject label.
%
%  'resultsFile': path to the betaseries_roi_connectivity.xlsx of the main
%  analysis. When given, the per-subject z values are read from it instead
%  of being recomputed for this one pair, so the figure shows exactly the
%  values that were tested (including any global demeaning, which cannot be
%  recomputed from a single pair).
%% =========================================================================
MASKDIRS = {fullfile(bidsPath, 'derivatives', 'rois_coreg', 'SUB')};

%% ── Arguments ────────────────────────────────────────────────────────────
narginchk(5, inf);
if ischar(roiA) || isstring(roiA); roiA = {char(roiA)}; end
if ischar(roiB) || isstring(roiB); roiB = {char(roiB)}; end
condA = char(condA); condB = char(condB);

pairList = {};
for a = 1:numel(roiA)
    for b = 1:numel(roiB)
        if strcmpi(roiA{a}, roiB{b}); continue; end   % no self-pairs
        pairList{end+1} = {char(roiA{a}), char(roiB{b})}; %#ok<AGROW>
    end
end
assert(~isempty(pairList), 'No valid ROI pairs from the names given.');

% Strip our own options out of varargin before passing the rest through.
[outDir,    passThrough] = take_option(varargin,   'outputDir', '');
[maskDirs,  passThrough] = take_option(passThrough,'maskDirs',  MASKDIRS);
% Fixed axis limits so panels are comparable across pairs. Values outside the
% range stay in the statistics - only the marker is off-screen - so a warning
% is issued and the count is printed on the panel.
[YLIM_DIFF, passThrough] = take_option(passThrough, 'ylimDiff', [-1 1]);
[YLIM_COND, passThrough] = take_option(passThrough, 'ylimCond', [-1 2.5]);

if isempty(outDir)
    outDir = fullfile(char(bidsPath), 'derivatives', ...
                      'betaseries_connectivity_RepetRegions', 'pairs');
end
if ~exist(outDir, 'dir'); mkdir(outDir); end

fprintf('=== Beta-series: %s vs %s ===\n', condA, condB);
for k = 1:numel(pairList)
    fprintf('  pair %d: %s -- %s\n', k, pairList{k}{1}, pairList{k}{2});
end
fprintf('  mask folders: %d\n\n', numel(maskDirs));

[resultsFile, passThrough] = take_option(passThrough, 'resultsFile', '');

%% ── Compute, with everything else held as in the group analysis ──────────
if isempty(char(resultsFile))
    T = run_betaseries_roi_connectivity(bidsPath, ...
            'pairs',      pairList, ...
            'maskDirs',   maskDirs, ...
            'conditions', unique({condA, condB}, 'stable'), ...
            'contrasts',  {{condA, condB}}, ...
            'plotWhich',  'none', ...          % figures are drawn here instead
            'outputDir',  outDir, ...
            passThrough{:});
    xls = fullfile(outDir, 'betaseries_roi_connectivity.xlsx');
else
    T   = table();
    xls = char(resultsFile);
    fprintf('  values read from %s\n', xls);
end

label = sprintf('%s_minus_%s', condA, condB);

% Rows for the cumulative summary, appended below.
newRows = {};

%% ── Re-read the per-subject values and draw ──────────────────────────────
assert(exist(xls,'file') == 2, ...
    'Expected per-subject values at %s but the group script wrote none.', xls);
S = readtable(xls, 'Sheet', 'Per_subject');

for k = 1:numel(pairList)
    pname  = sprintf('%s--%s', pairList{k}{1}, pairList{k}{2});
    pnameR = sprintf('%s--%s', pairList{k}{2}, pairList{k}{1});   % either order
    m = strcmp(S.pair, pname) | strcmp(S.pair, pnameR);
    if ~any(m)
        fprintf('  %s: not present in the results - check the ROI names.\n', pname);
        continue;
    end
    Sp = S(m, :);

    subs = unique(Sp.participant, 'stable');
    zA = nan(numel(subs),1); zB = nan(numel(subs),1);
    for s = 1:numel(subs)
        ia = strcmp(Sp.participant, subs{s}) & strcmp(Sp.condition, condA);
        ib = strcmp(Sp.participant, subs{s}) & strcmp(Sp.condition, condB);
        if any(ia); zA(s) = Sp.z(find(ia,1)); end
        if any(ib); zB(s) = Sp.z(find(ib,1)); end
    end
    ok = ~isnan(zA) & ~isnan(zB);
    zA = zA(ok); zB = zB(ok); n = numel(zA);
    if n < 3
        fprintf('  %s: only %d subject(s) with both conditions.\n', pname, n);
        continue;
    end

    d  = zA - zB;
    tv = mean(d) / (std(d)/sqrt(n));
    pv = 2 * (1 - tcdf_local(abs(tv), n-1));
    fprintf(['  %-44s n=%d  %s %+0.4f  %s %+0.4f  diff %+0.4f  ' ...
             't(%d)=%.2f  p=%.4f (uncorrected)\n'], ...
        pname, n, condA, mean(zA), condB, mean(zB), mean(d), n-1, tv, pv);

    newRows(end+1,:) = { ...
        char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
        label, pname, condA, condB, n, ...
        mean(zA), mean(zB), mean(d), tv, n-1, pv}; %#ok<AGROW>

    stem = matlab.lang.makeValidName(sprintf('%s__%s', pname, label));
    fig_difference(d, label, YLIM_DIFF, ...
        fullfile(outDir, [stem '_difference.png']));
    fig_conditions(zA, zB, condA, condB, YLIM_COND, ...
        fullfile(outDir, [stem '_conditions.png']));
end

%% ── Cumulative summary, appended not overwritten ─────────────────────────
% The group script rewrites betaseries_roi_connectivity.xlsx on every call, so
% that file only ever holds the last pair. This one accumulates: existing rows
% are read back and the new ones appended, with a timestamp so repeat runs of
% the same pair stay distinguishable rather than being silently merged.
if ~isempty(newRows)
    vn = {'run_time','contrast','pair','condA','condB','n', ...
          'mean_condA','mean_condB','diff','t','df','p_unc'};
    Tnew = cell2table(newRows, 'VariableNames', vn);

    sumFile = fullfile(outDir, 'pair_results_cumulative.xlsx');
    if exist(sumFile, 'file') == 2
        try
            Told = readtable(sumFile, 'Sheet', 'Pairs', 'TextType','char');
            % Only concatenate when the columns still line up; a changed
            % layout would otherwise throw away the history.
            if isequal(Told.Properties.VariableNames, vn)
                Tsum = [Told; Tnew];
                fprintf('\nAppended %d row(s) to %d existing.\n', ...
                    height(Tnew), height(Told));
            else
                bak = strrep(sumFile, '.xlsx', ...
                    sprintf('_old_%s.xlsx', datestr(now,'yyyymmdd_HHMMSS'))); %#ok<DATST>
                copyfile(sumFile, bak);
                Tsum = Tnew;
                fprintf(['\nExisting file has different columns; kept as\n  %s\n' ...
                         'and started a new one.\n'], bak);
            end
        catch ME
            warning('Could not read %s (%s); writing new rows only.', ...
                sumFile, ME.message);
            Tsum = Tnew;
        end
    else
        Tsum = Tnew;
        fprintf('\nStarted %s with %d row(s).\n', sumFile, height(Tnew));
    end

    writetable(Tsum, sumFile, 'Sheet', 'Pairs');
    fprintf('Summary: %s  (%d rows total)\n', sumFile, height(Tsum));
end

fprintf('Figures written to: %s\n', outDir);
end


%% =========================================================================
function [val, rest] = take_option(args, name, default)
% Pull one name-value pair out of varargin, returning the remainder.
val = default; rest = args; k = 1;
while k < numel(rest)
    if (ischar(rest{k}) || isstring(rest{k})) && strcmpi(char(rest{k}), name)
        val = rest{k+1};
        rest([k k+1]) = [];
        return;
    end
    k = k + 2;
end
end

%% =========================================================================
function fig_difference(d, label, YL, outFile)
col = [0.20 0.45 0.75];
n = numel(d);
fig = figure('Visible','off','Units','centimeters','Position',[2 2 9 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.15 0.68 0.62]);
hold(ax,'on');
yline(ax, 0, 'k--', 'LineWidth', 0.8);
x = 1 + 0.15*(rand(n,1)-0.5);
scatter(ax, x, d, 14, col, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor','none');
errorbar(ax, 1, mean(d), std(d)/sqrt(n), 'ko', 'LineWidth',1.0, ...
    'MarkerFaceColor','k','MarkerSize',2.5,'CapSize',4);
set(ax,'XTick',1,'XTickLabel',{strrep(label,'_','\_')}, ...
    'FontSize',9,'TickDir','out','Box','off');
xlim(ax,[0.5 1.5]); ylim(ax, YL);
nOut = sum(d < YL(1) | d > YL(2));
if nOut > 0
    warning('%d of %d values outside the fixed y range [%g %g].', nOut, n, YL(1), YL(2));
    text(ax, 0.98, 0.02, sprintf('%d off-scale', nOut), 'Units','normalized', ...
        'HorizontalAlignment','right','VerticalAlignment','bottom', ...
        'FontSize',7,'Color',[0.6 0.2 0.2]);
end
ylabel(ax,'\DeltaConnectivity (Fisher z)','FontSize',8);
ax.YLabel.Units='normalized'; ax.YLabel.Position=[-0.22 0.5 0];
hold(ax,'off');
exportgraphics(fig, outFile, 'Resolution', 1200, 'BackgroundColor','white');
close(fig);
end

%% =========================================================================
function fig_conditions(zA, zB, nameA, nameB, YL, outFile)
cols = [0.20 0.45 0.75; 0.85 0.45 0.20];
XPOS = [1 1.6];   % condition columns, closer together than the default 1 and 2
n = numel(zA);
fig = figure('Visible','off','Units','centimeters','Position',[2 2 9 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.15 0.68 0.62]);
hold(ax,'on');
yline(ax, 0, 'k--', 'LineWidth', 0.8);
% No jitter: the dots must sit exactly on the ends of their connecting lines.
for s = 1:n
    plot(ax, XPOS, [zA(s) zB(s)], '-', 'Color', [0.7 0.7 0.7 0.4], 'LineWidth', 0.4);
end
Z = [zA(:), zB(:)];
for c = 1:2
    scatter(ax, repmat(XPOS(c), n, 1), Z(:,c), 14, cols(c,:), 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor','none');
end
errorbar(ax, XPOS + [-0.13 0.13], mean(Z,1), std(Z,0,1)./sqrt(n), 'ko', ...
    'LineWidth',1.0, 'MarkerFaceColor','k','MarkerSize',2.5, ...
    'CapSize',4,'LineStyle','none');
set(ax,'XTick',XPOS,'XTickLabel',{strrep(nameA,'_','\_'), strrep(nameB,'_','\_')}, ...
    'FontSize',9,'TickDir','out','Box','off');
xlim(ax,[XPOS(1)-0.45 XPOS(2)+0.45]); ylim(ax, YL);
nOut = sum(Z(:) < YL(1) | Z(:) > YL(2));
if nOut > 0
    warning('%d of %d values outside the fixed y range [%g %g].', nOut, numel(Z), YL(1), YL(2));
    text(ax, 0.98, 0.02, sprintf('%d off-scale', nOut), 'Units','normalized', ...
        'HorizontalAlignment','right','VerticalAlignment','bottom', ...
        'FontSize',7,'Color',[0.6 0.2 0.2]);
end
ylabel(ax,'Connectivity (Fisher z)','FontSize',8);
ax.YLabel.Units='normalized'; ax.YLabel.Position=[-0.22 0.5 0];
hold(ax,'off');
exportgraphics(fig, outFile, 'Resolution', 1200, 'BackgroundColor','white');
close(fig);
end

%% =========================================================================
function p = tcdf_local(t, df)
if exist('tcdf','file') == 2; p = tcdf(t, df); return; end
x = df / (df + t^2);
p = 1 - 0.5*betainc(x, df/2, 0.5);
if t < 0; p = 1 - p; end
end

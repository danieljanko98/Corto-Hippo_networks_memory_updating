function T = plot_tail_distance_slopes(src, varargin)
% PLOT_TAIL_DISTANCE_SLOPES  Redraw the distance-slope figures from saved output.
%
% Standalone. Does not re-run the analysis and does not modify
% run_tail_distance_modulation.m. It reads the 'Trials' sheet that the
% analysis already wrote, recomputes the per-subject slopes with the same
% rule, and draws the figures — so you can restyle without a cluster run.
%
% The recomputed slopes are checked against the 'Slopes' sheet and any
% disagreement is reported, so a silent mismatch between this script and the
% analysis cannot go unnoticed.
%
% INPUT
%   src   either the .xlsx written by the analysis, or the folder holding it,
%         or the BIDS root (derivatives/tail_distance_modulation is assumed).
%
% OPTIONS
%   'rois'        {'Tail_L','Tail_R',...}  default: every ROI in the sheet
%   'minTrials'   8      must match the analysis, or the slopes will differ
%   'errorBar'    'ci95' | 'sem'           default 'ci95'
%   'matchYLim'   false  share one y-axis across ROIs (comparable panels)
%   'ylim'        []     force explicit slope-axis limits, e.g. [-6 6]
%   'violin'      true   half density behind the points
%   'subjectLines' false per-subject regression lines on the left panel
%   'trialCloud'  true   the centred single-trial scatter
%   'cloudSize'   10     trial marker size (points^2)
%   'cloudAlpha'  0.22   trial marker opacity
%   'centred'     true   side: 'right' points / 'left' density, or 'centre'
%   'ptSize'      9      subject marker size
%   'meanSize'    3      mean marker size
%   'cloudSizeCm' [8.5 7]  cloud figure size in cm
%   'slopeSizeCm' [6.0 7]  slope figure size in cm
%   'labelPad'    [-0.17 -0.14]  axis-label offsets, [yLabelX xLabelY]
%   'formats'     {'png','pdf'}
%   'suffix'      ''     appended to the filename, e.g. '_v2'
%   'outputDir'   ''     default: alongside the xlsx
%
% USAGE
%   plot_tail_distance_slopes('/data/projects/mega')
%   plot_tail_distance_slopes(xlsxPath, 'matchYLim', true, 'ylim', [-6 6])
%   plot_tail_distance_slopes(xlsxPath, 'rois', {'Tail_R'}, 'errorBar','sem')
%
% Daniel Janko, 2026

%% ── Options ──────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'src',        @(x) ischar(x)||isstring(x));
addParameter(p, 'rois',       {},        @iscell);
addParameter(p, 'minTrials',  8,         @isnumeric);
addParameter(p, 'errorBar',   'ci95',    @(x) any(strcmpi(x,{'ci95','sem'})));
addParameter(p, 'matchYLim',  false,     @islogical);
addParameter(p, 'ylim',       [],        @(x) isempty(x)||numel(x)==2);
addParameter(p, 'violin',     true,      @islogical);
% Left panel contents. Default is the group trajectory only: one line for the
% mean slope with its 95% CI band. Per-subject regression lines are available
% but off, because with ~28 subjects they crowd the panel and the spread they
% convey is already shown by the CI band and by the right-hand panel.
addParameter(p, 'subjectLines', false,   @islogical);
addParameter(p, 'trialCloud',   true,    @islogical);
% Trial-cloud appearance. MATLAB scatter sizes are in points^2, so the old
% default of 4 was a ~2 pt dot; at 10% opacity that is close to invisible on
% screen and in print. Raised, and exposed so it can be tuned per figure.
addParameter(p, 'cloudSize',    10,      @isnumeric);
addParameter(p, 'cloudAlpha',   0.22,    @(x) isnumeric(x) && x>0 && x<=1);
addParameter(p, 'side',       'right',   @(x) any(strcmpi(x,{'right','centre','center'})));
addParameter(p, 'ptSize',     9,         @isnumeric);
addParameter(p, 'meanSize',   3,         @isnumeric);
% Figure sizes in cm [width height], one per output file.
addParameter(p, 'cloudSizeCm', [8.5 7],  @(x) numel(x)==2);
addParameter(p, 'slopeSizeCm', [6.0 7],  @(x) numel(x)==2);
% Axis-label offsets in normalized axes units, [yLabelX xLabelY]. More
% negative pushes the label further from its axis. Axes margins below are
% set wide enough that these do not clip on export.
addParameter(p, 'labelPad',   [-0.17 -0.14], @(x) numel(x)==2);
addParameter(p, 'formats',    {'png','pdf'}, @iscell);
addParameter(p, 'suffix',     '',        @(x) ischar(x)||isstring(x));
addParameter(p, 'outputDir',  '',        @(x) ischar(x)||isstring(x));
parse(p, src, varargin{:});
opt = p.Results;

%% ── Locate the workbook ──────────────────────────────────────────────────
src = char(opt.src);
if exist(src,'file') == 2 && endsWith(lower(src), '.xlsx')
    xls = src;
else
    cand = { fullfile(src, 'tail_distance_modulation.xlsx'), ...
             fullfile(src, 'tail_distance_modulation_excl.xlsx'), ...
             fullfile(src, 'derivatives','tail_distance_modulation', ...
                      'tail_distance_modulation.xlsx'), ...
             fullfile(src, 'derivatives','tail_distance_modulation', ...
                      'tail_distance_modulation_excl.xlsx') };
    hit = find(cellfun(@(f) exist(f,'file')==2, cand), 1);
    if isempty(hit)
        error(['No workbook found. Looked for:\n  %s\n' ...
               'Pass the .xlsx path directly.'], strjoin(cand, '\n  '));
    end
    xls = cand{hit};
end
fprintf('workbook : %s\n', xls);

outputDir = char(opt.outputDir);
if isempty(outputDir); outputDir = fileparts(xls); end
if ~exist(outputDir,'dir'); mkdir(outputDir); end

%% ── Read the trials ──────────────────────────────────────────────────────
D = readtable(xls, 'Sheet', 'Trials');
need = {'participant','roi','beta','distance'};
miss = need(~ismember(need, D.Properties.VariableNames));
assert(isempty(miss), 'Trials sheet lacks: %s', strjoin(miss, ', '));

roiList = opt.rois;
if isempty(roiList); roiList = unique(D.roi, 'stable'); end
roiList = roiList(:)';

%% ── Per-subject slopes, same rule as the analysis ────────────────────────
Sl = struct();
for r = 1:numel(roiList)
    S    = D(strcmp(D.roi, roiList{r}), :);
    subs = unique(S.participant, 'stable');
    sl   = nan(numel(subs),1);
    for q = 1:numel(subs)
        m = strcmp(S.participant, subs{q});
        x = S.distance(m); y = S.beta(m);
        if numel(x) < opt.minTrials || std(x) == 0 || std(y) == 0; continue; end
        bq    = polyfit(x, y, 1);
        sl(q) = bq(1);
    end
    f = matlab.lang.makeValidName(roiList{r});
    Sl.(f) = struct('subs',{subs},'slope',sl,'trials',S);
end

% Cross-check against what the analysis reported, so this script drifting
% away from run_tail_distance_modulation.m becomes visible immediately.
try
    R = readtable(xls, 'Sheet', 'Slopes');
    fprintf('\n%-18s %10s %10s %s\n','ROI','recomputed','saved','check');
    for r = 1:numel(roiList)
        f = matlab.lang.makeValidName(roiList{r});
        v = Sl.(f).slope(~isnan(Sl.(f).slope));
        i = find(strcmp(R.ROI, roiList{r}), 1);
        if isempty(i); continue; end
        d  = abs(mean(v) - R.mean_slope(i));
        ok = d < 1e-6;
        fprintf('%-18s %+10.4f %+10.4f %s\n', roiList{r}, mean(v), ...
            R.mean_slope(i), ternary(ok,'ok', sprintf('MISMATCH %.2g', d)));
        if ~ok
            warning(['%s differs from the saved value. minTrials here is %d — ' ...
                     'it must match the analysis run.'], roiList{r}, opt.minTrials);
        end
    end
catch ME
    warning('Could not cross-check against the Slopes sheet (%s).', ME.message);
end

%% ── Shared y-limits if asked ─────────────────────────────────────────────
ylimUse = opt.ylim;
if isempty(ylimUse) && opt.matchYLim
    allv = [];
    for r = 1:numel(roiList)
        f = matlab.lang.makeValidName(roiList{r});
        allv = [allv; Sl.(f).slope(~isnan(Sl.(f).slope))]; %#ok<AGROW>
    end
    pad = 0.10 * range(allv);
    ylimUse = [min(allv)-pad, max(allv)+pad];
end

%% ── Draw ─────────────────────────────────────────────────────────────────
rows = {};
for r = 1:numel(roiList)
    f  = matlab.lang.makeValidName(roiList{r});
    v  = Sl.(f).slope(~isnan(Sl.(f).slope));
    if numel(v) < 3
        fprintf('%-18s too few subjects — skipped\n', roiList{r}); continue;
    end
    files = draw_one(Sl.(f).trials, Sl.(f).slope, Sl.(f).subs, roiList{r}, ...
                     outputDir, opt, ylimUse);
    sem   = std(v)/sqrt(numel(v));
    rows(end+1,:) = {roiList{r}, numel(v), mean(v), sem, ...
        mean(v)-tcrit(numel(v)-1)*sem, mean(v)+tcrit(numel(v)-1)*sem, ...
        files{1}, files{2}}; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', ...
    {'ROI','n','mean_slope','sem','ci_lo','ci_hi','file_cloud','file_slopes'});
fprintf('\n'); disp(T);
end

%% =========================================================================
function files = draw_one(S, slopes, subs, roiName, outputDir, opt, ylimUse)
% Two separate figures per ROI, each written to its own file:
%   <ROI>_cloud<suffix>   trial cloud with the group trajectory and 95% CI
%   <ROI>_slopes<suffix>  per-subject slopes, density and mean with 95% CI
col  = [0.20 0.45 0.75];
grey = [0.55 0.55 0.55];

Sc = S;
for q = 1:numel(subs)
    m = strcmp(Sc.participant, subs{q});
    if ~any(m); continue; end
    Sc.beta(m)     = Sc.beta(m)     - mean(Sc.beta(m));
    Sc.distance(m) = Sc.distance(m) - mean(Sc.distance(m));
end
v   = slopes(~isnan(slopes));
nS  = numel(v);
sem = std(v)/sqrt(nS);
if strcmpi(opt.errorBar,'ci95'); eb = tcrit(nS-1)*sem; else; eb = sem; end
safe = regexprep(roiName,'[^a-zA-Z0-9_]','_');

%% ── Figure 1: trial cloud with the group trajectory ──────────────────────
fig = figure('Visible','off','Units','centimeters', ...
    'Position',[2 2 opt.cloudSizeCm(1) opt.cloudSizeCm(2)]);
% Wider margins than the default so the offset labels are not clipped.
ax  = axes(fig,'Units','normalized','Position',[0.21 0.21 0.75 0.75]);
hold(ax,'on');

xr = [min(Sc.distance) max(Sc.distance)];
xx = linspace(xr(1),xr(2),60);
fill(ax,[xx fliplr(xx)], ...
     [(mean(v)+tcrit(nS-1)*sem)*xx, fliplr((mean(v)-tcrit(nS-1)*sem)*xx)], ...
     col,'FaceAlpha',0.16,'EdgeColor','none');
if opt.trialCloud
    scatter(ax,Sc.distance,Sc.beta,opt.cloudSize,col,'filled', ...
        'MarkerFaceAlpha',opt.cloudAlpha,'MarkerEdgeColor','none');
end
if opt.subjectLines
    for q = 1:numel(subs)
        m = strcmp(Sc.participant, subs{q});
        if sum(m) < 5; continue; end
        bq = polyfit(Sc.distance(m), Sc.beta(m), 1);
        plot(ax,xr,polyval(bq,xr),'-','Color',[grey 0.30],'LineWidth',0.3);
    end
end
plot(ax,xr,mean(v)*xr,'-','Color',[0.10 0.10 0.10],'LineWidth',1.8);
style_axes(ax);
xlim(ax, xr + [-0.05 0.05]*range(xr));
xlabel(ax,'Distance (centred)','FontSize',8);
ylabel(ax,'Beta (centred)','FontSize',8);
offset_labels(ax, opt.labelPad(1), opt.labelPad(2));
fCloud = export_fig_local(fig, fullfile(outputDir, ...
    sprintf('%s_cloud%s', safe, char(opt.suffix))), opt, opt.trialCloud);
close(fig);

%% ── Figure 2: per-subject slopes ─────────────────────────────────────────
fig = figure('Visible','off','Units','centimeters', ...
    'Position',[2 2 opt.slopeSizeCm(1) opt.slopeSizeCm(2)]);
ax  = axes(fig,'Units','normalized','Position',[0.36 0.21 0.60 0.75]);
hold(ax,'on');
yline(ax,0,'--','Color',[0.55 0.55 0.55],'LineWidth',0.7);

XC      = 1;
centred = any(strcmpi(opt.side,{'centre','center'}));
if centred; dxPts = 0; dxDen = 0; else; dxPts = 0.10; dxDen = -0.10; end

if opt.violin && nS >= 5 && exist('ksdensity','file') == 2
    [fD, yi] = ksdensity(v);
    fD = 0.26 * fD / max(fD);
    if centred
        fill(ax,[XC-fD, fliplr(XC+fD)],[yi, fliplr(yi)], ...
             col,'FaceAlpha',0.18,'EdgeColor','none');
    else
        fill(ax,[XC+dxDen-fD, repmat(XC+dxDen,1,numel(fD))],[yi, fliplr(yi)], ...
             col,'FaceAlpha',0.20,'EdgeColor','none');
    end
end

scatter(ax, XC + dxPts + beeswarm_x(v,0.075), v, opt.ptSize, col, 'filled', ...
    'MarkerFaceAlpha',0.75,'MarkerEdgeColor','none');
errorbar(ax, XC, mean(v), eb, 'o', 'Color',[0.10 0.10 0.10], 'LineWidth',1.0, ...
    'MarkerFaceColor',[0.10 0.10 0.10],'MarkerEdgeColor','none', ...
    'MarkerSize',opt.meanSize,'CapSize',5);

style_axes(ax);
set(ax,'XTick',[],'XColor','none');
if centred; xlim(ax,[XC-0.5 XC+0.5]); else; xlim(ax,[XC-0.55 XC+0.42]); end
if ~isempty(ylimUse); ylim(ax, ylimUse); end
ylabel(ax,'Slope (beta per unit distance)','FontSize',8);
offset_labels(ax, opt.labelPad(1) - 0.03, []);
fSlope = export_fig_local(fig, fullfile(outputDir, ...
    sprintf('%s_slopes%s', safe, char(opt.suffix))), opt, false);
close(fig);

files = {fCloud, fSlope};
end

%% =========================================================================
function first = export_fig_local(fig, base, opt, hasAlpha)
% hasAlpha: marker transparency is present, which MATLAB's vector PDF export
% silently drops - so that figure is written as a high-resolution image.
first = '';
for k = 1:numel(opt.formats)
    switch lower(opt.formats{k})
        case 'png'
            out = [base '.png'];
            exportgraphics(fig,out,'Resolution',1200,'BackgroundColor','white');
        case 'pdf'
            out = [base '.pdf'];
            if hasAlpha
                exportgraphics(fig,out,'ContentType','image', ...
                    'Resolution',1200,'BackgroundColor','white');
            else
                exportgraphics(fig,out,'ContentType','vector', ...
                    'BackgroundColor','white');
            end
        case {'eps','epsc'}
            out = [base '.eps'];
            exportgraphics(fig,out,'ContentType','vector','BackgroundColor','white');
        case 'svg'
            out = [base '.svg']; saveas(fig,out);
        otherwise
            continue;
    end
    if isempty(first); first = out; end
end
end

%% =========================================================================
function style_axes(ax)
set(ax,'FontSize',8,'TickDir','out','Box','off','Layer','top', ...
    'XColor',[0.25 0.25 0.25],'YColor',[0.25 0.25 0.25],'LineWidth',0.6);
end

%% =========================================================================
function offset_labels(ax, yx, xy)
% Push the axis labels away from their axis, in normalized axes units, so the
% spacing does not drift when the figure size changes. [] leaves that label
% alone; more negative moves it further out.
if ~isempty(yx)
    ax.YLabel.Units = 'normalized';
    p = ax.YLabel.Position; p(1) = yx; ax.YLabel.Position = p;
end
if ~isempty(xy)
    ax.XLabel.Units = 'normalized';
    p = ax.XLabel.Position; p(2) = xy; ax.XLabel.Position = p;
end
end

%% =========================================================================
function xo = beeswarm_x(v, halfWidth)
% Deterministic symmetric spread, so the figure is identical on every run and
% overlapping subjects stay visible.
v  = v(:); n = numel(v);
xo = zeros(n,1);
if n < 2; return; end
nb = max(1, min(n, round(sqrt(n)*1.8)));
ed = linspace(min(v),max(v),nb+1); ed(end) = ed(end) + eps(ed(end));
[~,~,bin] = histcounts(v, ed);
bin(bin == 0) = 1;
for b = unique(bin)'
    ix = find(bin == b); k = numel(ix);
    if k == 1; continue; end
    [~,o] = sort(v(ix));
    xo(ix(o)) = linspace(-1,1,k) * halfWidth * min(1, k/4);
end
end

%% =========================================================================
function tc = tcrit(df)
if exist('tinv','file') == 2; tc = tinv(0.975, df); else; tc = 1.96; end
end

%% =========================================================================
function o = ternary(c,a,b)
if c; o = a; else; o = b; end
end

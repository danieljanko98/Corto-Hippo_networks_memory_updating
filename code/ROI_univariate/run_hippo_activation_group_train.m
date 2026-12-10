function run_hippo_activation_group_train(bidsPath, outputDir, roiInclude)
% RUN_HIPPO_ACTIVATION_GROUP_TRAIN
% Group-level hippocampal subfield activation, TRAINING as the reference.
%
% Sibling of run_hippo_activation_group_notrain. Same data, same ROI set,
% same statistics; only the contrasts differ, so the two can be read side by
% side.
%
% Primary test (uncorrected):
%   TRAIN vs NOUPDATE — paired t-test per ROI
%
% Secondary test (uncorrected):
%   TRAIN vs UPDATE — paired t-test per ROI
%
% Also reported, so the three conditions form a closed set:
%   UPDATE vs NOUPDATE, and TRAIN vs NonSwap (NOUPDATE + POST_SWAP pooled)
%
% Two figures produced:
%   Fig 1 — TRAIN vs NOUPDATE (primary)
%   Fig 2 — TRAIN vs UPDATE (secondary)
%
% A NOTE ON COMPARING AGAINST TRAINING. Training trials differ from the test
% conditions in more than the manipulation: different runs, a different point
% in the session, and no swap structure. A TRAIN-vs-X difference therefore
% carries session and run effects that the UPDATE-vs-NOUPDATE contrast does
% not, and should not be read as though it were matched the same way.
%
% Inputs:
%   bidsPath  — BIDS root
%   outputDir — (optional) Default: <bidsPath>/derivatives/hippo_activation/group/
%
% Usage:
%   run_hippo_activation_group_notrain('/data/projects/mega')
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Paths
%% -------------------------------------------------------------------------

if nargin < 2 || isempty(outputDir)
    outputDir = fullfile(bidsPath, 'derivatives', 'hippo_activation', 'group');
end
if ~exist(outputDir, 'dir'); mkdir(outputDir); end

%% ── ROIs entering the analysis ───────────────────────────────────────────────
% Fixed a priori. Everything else in the subject files (BA35/BA36, whole-
% hippocampus HO masks) is excluded before testing, so FDR spans only these.
if nargin < 3 || isempty(roiInclude)
    ROI_INCLUDE = { ...
        'CA1_L', 'CA1_R', ...
        'CA2_L', 'CA2_R', ...
        'CA3_L', 'CA3_R', ...
        'DG_L',  'DG_R',  ...
        'ErC_L', 'ErC_R', ...
        'PhC_L', 'PhC_R', ...
        'Sub_L', 'Sub_R', ...
        'Tail_L','Tail_R'};
else
    ROI_INCLUDE = roiInclude;
end

%% ── Permutation settings ─────────────────────────────────────────────────────
% Sign-flip permutations for the max-statistic FWE correction. With n ~ 26
% there are 2^26 (~67 million) possible sign-flips, so 10,000 random draws is
% ample; the smallest attainable p is 1/N_PERM_FWE.
N_PERM_FWE = 10000;
PERM_SEED  = 42;     % reproducible

fprintf('=== hippo_activation GROUP (TRAIN reference) ===\n');
fprintf('bidsPath  : %s\n', bidsPath);
fprintf('outputDir : %s\n\n', outputDir);

%% -------------------------------------------------------------------------
%  Find subjects
%% -------------------------------------------------------------------------

hits = dir(fullfile(bidsPath, 'derivatives', 'roi_betas_lsa', ...
    'sub-*', 'roi_betas_lsa.mat'));

if isempty(hits)
    error('No roi_betas_lsa.mat files found under:\n  %s', ...
        fullfile(bidsPath, 'derivatives', 'roi_betas_lsa'));
end

subFiles = fullfile({hits.folder}, {hits.name});
nSubs    = numel(subFiles);
fprintf('Found %d subjects.\n', nSubs);

%% -------------------------------------------------------------------------
%  Load all subjects
%% -------------------------------------------------------------------------

roiNames   = [];
roiFlds    = [];
allUpdate  = [];
allNo      = [];
allPS      = [];
allControl = [];
allTrain   = [];
subLabels  = {};

% Conditions stored in fixed order inside roi_betas_lsa.mat
COND_IDX = struct('TRAIN', 1, 'UPDATE', 2, 'NOUPDATE', 3, 'POST_SWAP', 4);

skipS = {}; skipWhy = {};
for s = 1:nSubs
    [~, subLabel] = fileparts(hits(s).folder);
    subLabels{s}  = subLabel;
    try
        tmp = load(subFiles{s}, 'roi_betas_lsa');
        rb  = tmp.roi_betas_lsa;
    catch ME
        fprintf('  SKIPPED %s: %s\n', subLabel, ME.message);
        skipS{end+1} = subLabel; skipWhy{end+1} = ['roi_betas_lsa.mat unreadable: ' ME.message]; %#ok<AGROW>
        continue;   % its columns stay NaN and drop out of every test
    end

    if isempty(roiNames)
        roiNames   = rb.roi_names(:)';
        roiFlds    = rb.field_names(:)';
        nROIs      = numel(roiNames);
        allUpdate  = nan(nROIs, nSubs);
        allNo      = nan(nROIs, nSubs);
        allPS      = nan(nROIs, nSubs);
        allControl = nan(nROIs, nSubs);
        allTrain   = nan(nROIs, nSubs);
        fprintf('ROIs (%d): %s\n\n', nROIs, strjoin(roiNames, ', '));
    end

    for r = 1:nROIs
        fld = roiFlds{r};
        if ~isfield(rb, fld); continue; end
        m = rb.(fld).feedback_mean;   % [nCond × 1], order: TRAIN UPDATE NOUPDATE POST_SWAP
        if numel(m) < 4; continue; end
        allTrain(r, s)  = m(COND_IDX.TRAIN);
        allUpdate(r, s) = m(COND_IDX.UPDATE);
        allNo(r, s)     = m(COND_IDX.NOUPDATE);
        allPS(r, s)     = m(COND_IDX.POST_SWAP);
        allControl(r,s) = mean([allNo(r,s), allPS(r,s)], 'omitnan');
    end

    fprintf('  Loaded: %s\n', subLabel);
end
fprintf('\n');
mega_subject_report(fullfile(outputDir, 'subjects.tsv'), bidsPath, ...
    setdiff(subLabels, skipS, 'stable'), skipS, skipWhy);

%% ── Restrict to the ROIs of interest ─────────────────────────────────────────
% Applied BEFORE the statistics, so FDR corrects across only these ROIs — a
% genuine gain in sensitivity, but only legitimate because the set is fixed a
% priori. Narrowing it after seeing results would invalidate the correction.
[roiNames, keepIdx] = filter_rois(roiNames, ROI_INCLUDE);
nROIs      = numel(roiNames);
if ~isempty(roiFlds); roiFlds = roiFlds(keepIdx); end
allUpdate  = allUpdate(keepIdx, :);
allNo      = allNo(keepIdx, :);
allPS      = allPS(keepIdx, :);
allControl = allControl(keepIdx, :);
allTrain   = allTrain(keepIdx, :);
fprintf('\n');

%% ── Outlier report ───────────────────────────────────────────────────────────
% REPORTING ONLY — nothing is excluded or down-weighted. Whether an extreme
% value should be removed depends on whether it has an identifiable cause (a
% misplaced ROI mask, a failed extraction), and that is a judgement rather than
% a threshold. What the script can do is make sure you see them.
%
% The tests below drop NaNs but otherwise weight every subject equally, so a
% single aberrant value enters a paired t-test at full strength. With n ~ 26
% that is enough to create or destroy an effect on its own.
%
% Robust z is used (median and MAD rather than mean and SD) so that the outlier
% does not inflate the very reference it is being judged against.
outl = report_outliers(struct( ...
    'TRAIN_minus_NOUPDATE',    allTrain   - allNo, ...
    'TRAIN_minus_UPDATE',      allTrain   - allUpdate, ...
    'UPDATE_minus_NOUPDATE',   allUpdate  - allNo, ...
    'TRAIN_minus_NonSwap',     allTrain   - allControl), ...
    roiNames, subLabels, 3.5);

%% -------------------------------------------------------------------------
%  PRIMARY: TRAIN vs NOUPDATE — uncorrected paired t-test
%% -------------------------------------------------------------------------

t_primary = nan(nROIs, 1);
p_primary = nan(nROIs, 1);
d_primary = nan(nROIs, 1);
w_primary = nan(nROIs, 1);
n_primary = nan(nROIs, 1);

for r = 1:nROIs
    d    = allTrain(r,:) - allNo(r,:);
    keep = ~isnan(d);
    d    = d(keep);
    n    = numel(d);
    if n < 3; continue; end
    mu = mean(d);  se = std(d)/sqrt(n);
    t_primary(r) = mu / se;
    p_primary(r) = 2 * (1 - tcdf_approx(abs(t_primary(r)), n-1));
    d_primary(r) = mu / std(d);
    w_primary(r) = wilcoxon_signedrank(d);
    n_primary(r) = n;
end

% Signed normal deviate with the same two-tailed p as the t-test. Comparable
% across tests with different df, and the form fMRI papers usually report.
z_primary   = p_to_z(p_primary, t_primary);
zw_primary  = p_to_z(w_primary, t_primary);

fprintf('--- PRIMARY: TRAIN vs NOUPDATE (uncorrected) ---\n');
fprintf('  %-12s  %4s  %8s  %7s  %8s  %7s\n', 'ROI','n','t','z','p','d');
fprintf('  %s\n', repmat('-',1,56));
for r = 1:nROIs
    if isnan(p_primary(r)); continue; end
    sig = ''; if p_primary(r) < 0.05; sig = '*'; end
    if p_primary(r) < 0.01; sig = '**'; end
    if p_primary(r) < 0.001; sig = '***'; end
    fprintf('  %-12s  %4d  %8.3f  %7.3f  %8.4f  %7.3f  %s\n', ...
        roiNames{r}, n_primary(r), t_primary(r), z_primary(r), ...
        p_primary(r), d_primary(r), sig);
end
fprintf('\n');

%% -------------------------------------------------------------------------
%  SECONDARY: TRAIN vs UPDATE — uncorrected paired t-test
%% -------------------------------------------------------------------------

t_sec = nan(nROIs, 1);
p_sec = nan(nROIs, 1);
d_sec = nan(nROIs, 1);
w_sec = nan(nROIs, 1);
n_sec = nan(nROIs, 1);

for r = 1:nROIs
    d    = allTrain(r,:) - allUpdate(r,:);
    keep = ~isnan(d);
    d    = d(keep);
    n    = numel(d);
    if n < 3; continue; end
    mu = mean(d);  se = std(d)/sqrt(n);
    t_sec(r) = mu / se;
    p_sec(r) = 2 * (1 - tcdf_approx(abs(t_sec(r)), n-1));
    d_sec(r) = mu / std(d);
    w_sec(r) = wilcoxon_signedrank(d);
    n_sec(r) = n;
end

z_sec  = p_to_z(p_sec, t_sec);
zw_sec = p_to_z(w_sec, t_sec);

fprintf('--- SECONDARY: TRAIN vs UPDATE (uncorrected) ---\n');
fprintf('  %-12s  %4s  %8s  %7s  %8s  %7s\n', 'ROI','n','t','z','p','d');
fprintf('  %s\n', repmat('-',1,56));
for r = 1:nROIs
    if isnan(p_sec(r)); continue; end
    sig = ''; if p_sec(r) < 0.05; sig = '*'; end
    if p_sec(r) < 0.01; sig = '**'; end
    if p_sec(r) < 0.001; sig = '***'; end
    fprintf('  %-12s  %4d  %8.3f  %7.3f  %8.4f  %7.3f  %s\n', ...
        roiNames{r}, n_sec(r), t_sec(r), z_sec(r), p_sec(r), d_sec(r), sig);
end
fprintf('\n');

%% -------------------------------------------------------------------------
%  THREE-WAY: TRAIN vs UPDATE vs NOUPDATE — pairwise paired t-tests
%  Pairs: (1) TRAIN vs UPDATE = secondary  (2) UPDATE vs NOUPDATE = t_tu
%         (3) TRAIN vs NOUPDATE = primary
%  The t_tn slot additionally carries TRAIN vs NonSwap (pooled control).
%  FDR correction applied across ROIs for each pair separately.
%% -------------------------------------------------------------------------

t_tu = nan(nROIs,1);  p_tu = nan(nROIs,1);  d_tu = nan(nROIs,1);  w_tu = nan(nROIs,1);
t_tn = nan(nROIs,1);  p_tn = nan(nROIs,1);  d_tn = nan(nROIs,1);  w_tn = nan(nROIs,1);
n_tu = nan(nROIs,1);  n_tn = nan(nROIs,1);
% TRAIN vs NOUPDATE reuses t_primary / p_primary / d_primary;
% TRAIN vs UPDATE reuses t_sec / p_sec / d_sec

for r = 1:nROIs
    % UPDATE vs NOUPDATE  (the t_tu slot; named tu for historical reasons)
    diff = allUpdate(r,:) - allNo(r,:);
    keep = ~isnan(diff);  diff = diff(keep);  n = numel(diff);
    if n >= 3
        mu = mean(diff); se = std(diff)/sqrt(n);
        t_tu(r) = mu/se;
        p_tu(r) = 2*(1 - tcdf_approx(abs(t_tu(r)), n-1));
        d_tu(r) = mu/std(diff);
        w_tu(r) = wilcoxon_signedrank(diff);
        n_tu(r) = n;
    end
    % TRAIN vs NonSwap (pooled NOUPDATE + POST_SWAP), reported as an extra
    diff = allTrain(r,:) - allControl(r,:);
    keep = ~isnan(diff);  diff = diff(keep);  n = numel(diff);
    if n >= 3
        mu = mean(diff); se = std(diff)/sqrt(n);
        t_tn(r) = mu/se;
        p_tn(r) = 2*(1 - tcdf_approx(abs(t_tn(r)), n-1));
        d_tn(r) = mu/std(diff);
        w_tn(r) = wilcoxon_signedrank(diff);
        n_tn(r) = n;
    end
end

% ── FDR correction, across ROIs within each comparison ───────────────────────
% Test type and multiple-comparison correction are ORTHOGONAL. Wilcoxon handles
% the distributional assumption; FDR handles the number of tests. Choosing the
% non-parametric test does not remove the multiplicity problem, so the Wilcoxon
% p-values are corrected here exactly as the t-test ones are.
p_tu_fdr      = fdr_bh(p_tu);
p_tn_fdr      = fdr_bh(p_tn);
p_primary_fdr = fdr_bh(p_primary);   % TRAIN vs NOUPDATE
p_sec_fdr     = fdr_bh(p_sec);       % TRAIN vs UPDATE

w_tu_fdr      = fdr_bh(w_tu);
w_tn_fdr      = fdr_bh(w_tn);
w_primary_fdr = fdr_bh(w_primary);
w_sec_fdr     = fdr_bh(w_sec);

%% ── Max-statistic permutation, family-wise error ─────────────────────────────
% An alternative to FDR that suits correlated ROIs better.
%
% For paired data the exchangeable unit is the SIGN of each subject's
% difference — shuffling condition labels within a subject is the same thing.
% On each permutation the same sign-flip is applied to EVERY ROI, which
% preserves the correlation between subfields, and the MAXIMUM |t| across ROIs
% is recorded. Comparing each observed |t| against that distribution controls
% the family-wise error rate exactly, and adapts to whatever the true
% correlation is rather than assuming independence as FDR does.
%
% NOTE ON WHY THE MAXIMUM. Permuting a region that was SELECTED for having an
% extreme statistic does not correct for the selection — the null is built as
% though that region were the only one examined, so the observed value sits
% outside it by construction. Under a pure null that procedure returns a
% "significant" region in roughly half of datasets. Taking the max across all
% ROIs is what accounts for having looked at 16 of them.
fprintf('Max-statistic permutation (%d sign-flips)...\n', N_PERM_FWE);

pfwe_primary = maxstat_perm(allTrain  - allNo,      t_primary, N_PERM_FWE, PERM_SEED);
pfwe_sec     = maxstat_perm(allTrain  - allUpdate,  t_sec,     N_PERM_FWE, PERM_SEED);
pfwe_tu      = maxstat_perm(allUpdate - allNo,      t_tu,      N_PERM_FWE, PERM_SEED);
pfwe_tn      = maxstat_perm(allTrain  - allControl, t_tn,      N_PERM_FWE, PERM_SEED);

% Signed normal deviates, matching each p-value. Sign always comes from the
% t-statistic, since the Wilcoxon p is unsigned.
z_tu          = p_to_z(p_tu,          t_tu);
z_tn          = p_to_z(p_tn,          t_tn);
z_tu_fdr      = p_to_z(p_tu_fdr,      t_tu);
z_tn_fdr      = p_to_z(p_tn_fdr,      t_tn);
z_primary_fdr = p_to_z(p_primary_fdr, t_primary);
z_sec_fdr     = p_to_z(p_sec_fdr,     t_sec);

zw_tu_fdr      = p_to_z(w_tu_fdr,      t_tu);
zw_tn_fdr      = p_to_z(w_tn_fdr,      t_tn);
zw_primary_fdr = p_to_z(w_primary_fdr, t_primary);
zw_sec_fdr     = p_to_z(w_sec_fdr,     t_sec);

%% ── Wilcoxon results, FDR-corrected ──────────────────────────────────────────
% Printed separately because the PRIMARY and SECONDARY sections above run
% before the correction is available, and are labelled uncorrected accordingly.
% This is the table to report if the signed-rank test is the primary analysis.
fprintf('\n--- WILCOXON signed-rank, FDR-corrected across ROIs ---\n');
wSets   = {w_primary, w_sec, w_tu, w_tn};
wFdrSet = {w_primary_fdr, w_sec_fdr, w_tu_fdr, w_tn_fdr};
tSets   = {t_primary, t_sec, t_tu, t_tn};
wNames  = {'TRAIN vs NOUPDATE', 'TRAIN vs UPDATE', ...
           'UPDATE vs NOUPDATE', 'TRAIN vs NonSwap'};

for c = 1:numel(wNames)
    fprintf('\n  %s\n', wNames{c});
    fprintf('    %-12s %10s %10s %8s\n', 'ROI', 'w_p', 'w_p_FDR', 'dir');
    fprintf('    %s\n', repmat('-', 1, 44));
    [~, ord] = sort(wSets{c});
    for ri = 1:nROIs
        r = ord(ri);
        if isnan(wSets{c}(r)); continue; end
        sig = '';
        if wFdrSet{c}(r) < 0.05;  sig = '*';   end
        if wFdrSet{c}(r) < 0.01;  sig = '**';  end
        if wFdrSet{c}(r) < 0.001; sig = '***'; end
        dirStr = '+';
        if tSets{c}(r) < 0; dirStr = '-'; end
        fprintf('    %-12s %10.4f %10.4f %8s %s\n', ...
            roiNames{r}, wSets{c}(r), wFdrSet{c}(r), dirStr, sig);
    end
end
fprintf('\n');

fprintf('--- THREE-WAY: TRAIN / UPDATE / NOUPDATE (uncorrected | FDR) ---\n');
fprintf('  %-12s  %9s  %9s  %9s  %9s  %9s  %9s\n', ...
    'ROI','p(T-U)','p_fdr','p(U-N)','p_fdr','p(T-N)','p_fdr');
fprintf('  %s\n', repmat('-',1,72));
for r = 1:nROIs
    % T-U = secondary, U-N = t_tu, T-N = primary
    any_sig = (~isnan(p_sec(r))     && p_sec(r)     < 0.05) || ...
              (~isnan(p_tu(r))      && p_tu(r)      < 0.05) || ...
              (~isnan(p_primary(r)) && p_primary(r) < 0.05);
    if ~any_sig; continue; end
    fprintf('  %-12s  %9.4f  %9.4f  %9.4f  %9.4f  %9.4f  %9.4f\n', ...
        roiNames{r}, ...
        p_sec(r), p_sec_fdr(r), ...
        p_tu(r), p_tu_fdr(r), ...
        p_primary(r), p_primary_fdr(r));
end
fprintf('\n');

%% -------------------------------------------------------------------------
%  FIGURE 1 — Primary: TRAIN vs NOUPDATE  (one figure per significant ROI)
%% -------------------------------------------------------------------------

% Green for TRAIN throughout, matching Figures 3 and 4, so the reference
% condition is the same colour wherever it appears.
colTrainP = [0.20 0.65 0.30];   % green
colNoP    = [0.75 0.75 0.75];   % gray

for r = 1:nROIs
    if isnan(p_primary(r)) || p_primary(r) >= 0.05
        continue;
    end

    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 9 9]);
    ax  = axes(fig, 'Units', 'normalized', 'Position', [0.20 0.15 0.68 0.62]);
    hold(ax, 'on');

    vals   = {allTrain(r,:), allNo(r,:)};
    colors = [colTrainP; colNoP];

    for c = 1:2
        v     = vals{c};
        valid = ~isnan(v);
        x_jit = c + 0.15 * (rand(1, sum(valid)) - 0.5);
        scatter(ax, x_jit, v(valid), 25, colors(c,:), 'filled', 'MarkerFaceAlpha', 0.5);
    end

    gm  = cellfun(@(v) nanmean(v), vals);
    gse = cellfun(@(v) nanstd(v) / sqrt(sum(~isnan(v))), vals);
    errorbar(ax, 1:2, gm, gse, 'ko', 'LineWidth', 1.2, 'MarkerFaceColor', 'k', ...
        'MarkerSize', 4, 'CapSize', 5);

    all_vals = [allTrain(r, ~isnan(allTrain(r,:))), allNo(r, ~isnan(allNo(r,:)))];
    ylim(ax, [min(all_vals) - 1, max(all_vals) + 1]);

    xlim(ax, [0.5 2.5]);
    set(ax, 'XTick', 1:2, 'XTickLabel', {'TRAIN','NOUPDATE'}, 'FontSize', 9, ...
        'TickDir', 'out', 'Box', 'off');
    ylabel(ax, 'Mean beta (a.u.)', 'FontSize', 8);
    ax.YLabel.Units    = 'normalized';
    ax.YLabel.Position = [-0.22, 0.5, 0];

    % Significance stars
    if p_primary(r) < 0.001;     sig = '***';
    elseif p_primary(r) < 0.01;  sig = '**';
    else;                         sig = '*';
    end
    text(ax, 0.5, 1.02, sig, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', [0.1 0.1 0.1], 'Clip', 'off');

    hold(ax, 'off');

    safeName = regexprep(roiNames{r}, '[^a-zA-Z0-9_]', '_');
    pngFile  = fullfile(outputDir, sprintf('primary_TRAIN_NOUPDATE__%s.png', safeName));
    svgFile = save_fig_both(fig, pngFile, 1200);
    close(fig);
    fprintf('Saved: %s\n       %s\n', pngFile, svgFile);
end

%% -------------------------------------------------------------------------
%  FIGURE 2 — Secondary: TRAIN vs UPDATE  (one figure per significant ROI)
%% -------------------------------------------------------------------------

colTrainS = [0.20 0.65 0.30];   % green, as in Figure 1
colUpdS   = [0.20 0.45 0.75];   % blue

for r = 1:nROIs
    if isnan(p_sec(r)) || p_sec(r) >= 0.05
        continue;
    end

    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 9 9]);
    ax  = axes(fig, 'Units', 'normalized', 'Position', [0.20 0.15 0.68 0.62]);
    hold(ax, 'on');

    vals   = {allTrain(r,:), allUpdate(r,:)};
    colors = [colTrainS; colUpdS];

    for c = 1:2
        v     = vals{c};
        valid = ~isnan(v);
        x_jit = c + 0.15 * (rand(1, sum(valid)) - 0.5);
        scatter(ax, x_jit, v(valid), 25, colors(c,:), 'filled', 'MarkerFaceAlpha', 0.5);
    end

    gm  = cellfun(@(v) nanmean(v), vals);
    gse = cellfun(@(v) nanstd(v) / sqrt(sum(~isnan(v))), vals);
    errorbar(ax, 1:2, gm, gse, 'ko', 'LineWidth', 1.2, 'MarkerFaceColor', 'k', ...
        'MarkerSize', 4, 'CapSize', 5);

    all_vals = [allTrain(r, ~isnan(allTrain(r,:))), allUpdate(r, ~isnan(allUpdate(r,:)))];
    ylim(ax, [min(all_vals) - 1, max(all_vals) + 1]);

    xlim(ax, [0.5 2.5]);
    set(ax, 'XTick', 1:2, 'XTickLabel', {'TRAIN','UPDATE'}, 'FontSize', 9, ...
        'TickDir', 'out', 'Box', 'off');
    ylabel(ax, 'Mean beta (a.u.)', 'FontSize', 8);
    ax.YLabel.Units    = 'normalized';
    ax.YLabel.Position = [-0.22, 0.5, 0];

    % Significance stars
    if p_sec(r) < 0.001;     sig = '***';
    elseif p_sec(r) < 0.01;  sig = '**';
    else;                     sig = '*';
    end
    text(ax, 0.5, 1.02, sig, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 14, 'FontWeight', 'bold', 'Color', [0.1 0.1 0.1], 'Clip', 'off');

    hold(ax, 'off');

    safeName = regexprep(roiNames{r}, '[^a-zA-Z0-9_]', '_');
    pngFile  = fullfile(outputDir, sprintf('secondary_TRAIN_UPDATE__%s.png', safeName));
    svgFile = save_fig_both(fig, pngFile, 1200);
    close(fig);
    fprintf('Saved: %s\n       %s\n', pngFile, svgFile);
end

%% -------------------------------------------------------------------------
%  FIGURE 3 — Three-way: TRAIN / UPDATE / NOUPDATE — individual per sig ROI
%% -------------------------------------------------------------------------

colTrain  = [0.20 0.65 0.30];   % green
colUpdate = [0.20 0.45 0.75];   % blue
colNo     = [0.75 0.75 0.75];   % gray

for r = 1:nROIs
    % Bars are TRAIN / UPDATE / NOUPDATE, so the brackets map as
    %   (1,2) TRAIN-UPDATE    = secondary
    %   (2,3) UPDATE-NOUPDATE = t_tu
    %   (1,3) TRAIN-NOUPDATE  = primary
    sig_tu = ~isnan(p_sec(r))     && p_sec(r)     < 0.05;
    sig_un = ~isnan(p_tu(r))      && p_tu(r)      < 0.05;
    sig_tn = ~isnan(p_primary(r)) && p_primary(r) < 0.05;

    if ~(sig_tu || sig_un || sig_tn); continue; end

    fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 10 9]);
    ax  = axes(fig, 'Units', 'normalized', 'Position', [0.18 0.14 0.70 0.52]);
    hold(ax, 'on');

    vals   = {allTrain(r,:), allUpdate(r,:), allNo(r,:)};
    colors = [colTrain; colUpdate; colNo];

    for c = 1:3
        v     = vals{c};
        valid = ~isnan(v);
        x_jit = c + 0.15 * (rand(1, sum(valid)) - 0.5);
        scatter(ax, x_jit, v(valid), 25, colors(c,:), 'filled', 'MarkerFaceAlpha', 0.5);
    end

    gm  = cellfun(@(v) nanmean(v),                            vals);
    gse = cellfun(@(v) nanstd(v) / sqrt(sum(~isnan(v))),     vals);
    errorbar(ax, 1:3, gm, gse, 'ko', 'LineWidth', 1.2, 'MarkerFaceColor', 'k', ...
        'MarkerSize', 4, 'CapSize', 5);

    % Y limits — data range ±1, then extended above for brackets
    all_vals = [allTrain(r,  ~isnan(allTrain(r,:))), ...
                allUpdate(r, ~isnan(allUpdate(r,:))), ...
                allNo(r,     ~isnan(allNo(r,:)))];
    if isempty(all_vals)
        y_lo = -1;  data_hi = 1;
    else
        y_lo    = min(all_vals) - 1;
        data_hi = max(all_vals) + 1;
    end
    y_range = max(data_hi - y_lo, 0.01);

    % Collect significant pairs in order (short brackets first)
    sig_pairs = {};
    if sig_tu; sig_pairs{end+1} = [1, 2, p_sec(r)];     end
    if sig_un; sig_pairs{end+1} = [2, 3, p_tu(r)];      end
    if sig_tn; sig_pairs{end+1} = [1, 3, p_primary(r)]; end

    n_bkts  = numel(sig_pairs);
    bkt_gap = 0.18 * y_range;
    y_hi    = data_hi + (n_bkts + 0.3) * bkt_gap;
    ylim(ax, [y_lo, y_hi]);

    % Draw brackets in data units
    tick_len = 0.025 * y_range;
    for b = 1:n_bkts
        x1 = sig_pairs{b}(1);  x2 = sig_pairs{b}(2);  pv = sig_pairs{b}(3);
        if pv < 0.001; stars = '***'; elseif pv < 0.01; stars = '**'; else; stars = '*'; end
        yb = data_hi + b * bkt_gap;
        line(ax, [x1 x2], [yb yb], 'Color','k','LineWidth',0.8);
        line(ax, [x1 x1], [yb-tick_len yb], 'Color','k','LineWidth',0.8);
        line(ax, [x2 x2], [yb-tick_len yb], 'Color','k','LineWidth',0.8);
        text(ax, (x1+x2)/2, yb, stars, ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontSize', 10, 'FontWeight','bold','Color',[0.1 0.1 0.1]);
    end

    xlim(ax, [0.5 3.5]);
    set(ax, 'XTick', 1:3, 'XTickLabel', {'TRAIN','UPDATE','NOUPDATE'}, 'FontSize', 9, ...
        'TickDir', 'out', 'Box', 'off');
    ylabel(ax, 'Mean beta (a.u.)', 'FontSize', 8);
    ax.YLabel.Units    = 'normalized';
    ax.YLabel.Position = [-0.22, 0.5, 0];

    % ROI title above axes (normalized) — placed well above bracket region
    dispName = roi_display_name(roiNames{r});
    title_y  = 1.20 + 0.12 * n_bkts;   % shift up per bracket level
    text(ax, 0.5, title_y, dispName, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', 10, 'FontWeight', 'bold', ...
        'Clip', 'off');

    hold(ax, 'off');

    safeName = regexprep(roiNames{r}, '[^a-zA-Z0-9_]', '_');
    pngFile  = fullfile(outputDir, sprintf('threeway_TRAIN_UPDATE_NOUPDATE__%s.png', safeName));
    svgFile = save_fig_both(fig, pngFile, 1200);
    close(fig);
    fprintf('Saved: %s\n       %s\n', pngFile, svgFile);
end

%% -------------------------------------------------------------------------
%  FIGURE 4 — Master: TRAIN / UPDATE / NOUPDATE — all ROIs regardless of sig
%% -------------------------------------------------------------------------

nCols   = min(nROIs, 4);
nRows   = ceil(nROIs / nCols);

fw = nCols * 5.5 + 1.5;   % figure width  (cm)
fh = nRows * 5.5 + 1.0;   % figure height (cm)

figM = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [2 2 fw fh]);

% Normalized margins and panel sizes
lm = 1.8 / fw;   rm = 0.4 / fw;
bm = 0.7 / fh;   tm = 0.8 / fh;
pw = (1 - lm - rm) / nCols;   % panel width (normalized)
ph = (1 - bm - tm) / nRows;   % panel height (normalized)
hgap = 0.0;
vgap = 0.0;

for r = 1:nROIs
    col = mod(r-1, nCols);
    row = floor((r-1) / nCols);

    % Axes position (bottom-left origin)
    ax_l = lm + col * (pw + hgap);
    ax_b = 1 - tm - (row + 1) * ph - row * vgap;
    ax_w = pw * 0.82;   % leave room for y-label on left column
    ax_h = ph * 0.60;   % leave room for title/brackets above

    axM = axes(figM, 'Units', 'normalized', 'Position', [ax_l ax_b ax_w ax_h]);
    hold(axM, 'on');

    vals   = {allTrain(r,:), allUpdate(r,:), allNo(r,:)};
    colors = [colTrain; colUpdate; colNo];

    for c = 1:3
        v     = vals{c};
        valid = ~isnan(v);
        x_jit = c + 0.12 * (rand(1, sum(valid)) - 0.5);
        scatter(axM, x_jit, v(valid), 12, colors(c,:), 'filled', 'MarkerFaceAlpha', 0.5);
    end

    gm  = cellfun(@(v) nanmean(v),                         vals);
    gse = cellfun(@(v) nanstd(v) / sqrt(sum(~isnan(v))),   vals);
    errorbar(axM, 1:3, gm, gse, 'ko', 'LineWidth', 1.0, 'MarkerFaceColor', 'k', ...
        'MarkerSize', 3, 'CapSize', 3);

    % Y limits
    all_vals = [allTrain(r,  ~isnan(allTrain(r,:))), ...
                allUpdate(r, ~isnan(allUpdate(r,:))), ...
                allNo(r,     ~isnan(allNo(r,:)))];
    if isempty(all_vals)
        y_lo = -1;  data_hi = 1;
    else
        y_lo    = min(all_vals) - 1;
        data_hi = max(all_vals) + 1;
    end
    y_range = max(data_hi - y_lo, 0.01);   % guard against zero range

    sig_tu_m = ~isnan(p_sec(r))     && p_sec(r)     < 0.05;
    sig_un_m = ~isnan(p_tu(r))      && p_tu(r)      < 0.05;
    sig_tn_m = ~isnan(p_primary(r)) && p_primary(r) < 0.05;

    sig_pairs_m = {};
    if sig_tu_m; sig_pairs_m{end+1} = [1, 2, p_sec(r)];     end
    if sig_un_m; sig_pairs_m{end+1} = [2, 3, p_tu(r)];      end
    if sig_tn_m; sig_pairs_m{end+1} = [1, 3, p_primary(r)]; end

    n_bkts_m  = numel(sig_pairs_m);
    bkt_gap_m = 0.20 * y_range;
    y_hi_m    = data_hi + max(n_bkts_m, 0.3) * bkt_gap_m;
    ylim(axM, [y_lo, y_hi_m]);

    tick_len_m = 0.025 * y_range;
    for b = 1:n_bkts_m
        x1 = sig_pairs_m{b}(1);  x2 = sig_pairs_m{b}(2);  pv = sig_pairs_m{b}(3);
        if pv < 0.001; stars = '***'; elseif pv < 0.01; stars = '**'; else; stars = '*'; end
        yb = data_hi + b * bkt_gap_m;
        line(axM, [x1 x2], [yb yb], 'Color','k','LineWidth',0.6);
        line(axM, [x1 x1], [yb-tick_len_m yb], 'Color','k','LineWidth',0.6);
        line(axM, [x2 x2], [yb-tick_len_m yb], 'Color','k','LineWidth',0.6);
        text(axM, (x1+x2)/2, yb, stars, ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontSize', 8, 'FontWeight','bold','Color',[0.1 0.1 0.1]);
    end

    xlim(axM, [0.5 3.5]);
    set(axM, 'XTick', 1:3, 'XTickLabel', {'T','U','N'}, 'FontSize', 7, ...
        'TickDir', 'out', 'Box', 'off');

    % Y-label only on leftmost column
    if col == 0
        ylabel(axM, 'Mean beta (a.u.)', 'FontSize', 6);
        axM.YLabel.Units    = 'normalized';
        axM.YLabel.Position = [-0.28, 0.5, 0];
    end

    % Panel title
    dispName = roi_display_name(roiNames{r});
    text(axM, 0.5, 1.05, dispName, 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'FontSize', 7, 'FontWeight', 'bold', 'Clip', 'off');

    hold(axM, 'off');
end

pngMaster = fullfile(outputDir, 'master_TRAIN_UPDATE_NOUPDATE_allROIs.png');
svgMaster = save_fig_both(figM, pngMaster, 600);
close(figM);
fprintf('Saved: %s\n', pngMaster);

%% -------------------------------------------------------------------------
%  Save
%% -------------------------------------------------------------------------

group.roiNames       = roiNames;
group.subLabels      = subLabels;
group.nSubs          = nSubs;
group.mean_update    = allUpdate;
group.mean_no        = allNo;
group.mean_ps        = allPS;
group.mean_control   = allControl;
group.mean_train     = allTrain;
group.t_primary      = t_primary;
group.p_primary      = p_primary;
group.p_primary_fdr  = p_primary_fdr;
group.d_primary      = d_primary;
group.w_primary      = w_primary;
group.t_sec          = t_sec;
group.p_sec          = p_sec;
group.d_sec          = d_sec;
group.w_sec          = w_sec;
group.t_tu           = t_tu;
group.p_tu           = p_tu;
group.p_tu_fdr       = p_tu_fdr;
group.d_tu           = d_tu;
group.t_tn           = t_tn;
group.p_tn           = p_tn;
group.p_tn_fdr       = p_tn_fdr;
group.d_tn           = d_tn;
group.w_tu           = w_tu;
group.w_tn           = w_tn;

% Wilcoxon p-values, FDR-corrected across ROIs within each comparison. These
% are the values to report if the signed-rank test is the primary analysis.
group.w_primary_fdr  = w_primary_fdr;
group.w_sec_fdr      = w_sec_fdr;
group.w_tu_fdr       = w_tu_fdr;
group.w_tn_fdr       = w_tn_fdr;
group.p_sec_fdr      = p_sec_fdr;
group.pfwe_primary   = pfwe_primary;   % max-stat permutation, FWE
group.pfwe_sec       = pfwe_sec;
group.pfwe_tu        = pfwe_tu;
group.pfwe_tn        = pfwe_tn;
group.nPermFWE       = N_PERM_FWE;
group.zw_primary_fdr = zw_primary_fdr;
group.zw_sec_fdr     = zw_sec_fdr;
group.zw_tu_fdr      = zw_tu_fdr;
group.zw_tn_fdr      = zw_tn_fdr;

% Subjects contributing to each test
group.n_primary      = n_primary;
group.n_sec          = n_sec;

% Flagged extreme values. Reporting only — none of these were excluded from
% the tests above.
group.outliers       = outl;

% Signed normal deviates. Each z matches the p-value of the same name, so
% whichever is reported the two agree.
group.z_primary      = z_primary;
group.z_primary_fdr  = z_primary_fdr;
group.zw_primary     = zw_primary;      % from the Wilcoxon p
group.z_sec          = z_sec;
group.zw_sec         = zw_sec;
group.z_tu           = z_tu;
group.z_tu_fdr       = z_tu_fdr;
group.z_tn           = z_tn;
group.z_tn_fdr       = z_tn_fdr;

outFile = fullfile(outputDir, 'hippo_activation_group_notrain.mat');
save(outFile, 'group', '-v7.3');
fprintf('Saved: %s\n', outFile);

% Long-format CSV: one row per ROI x comparison
cmpName = {'TRAIN-NOUPDATE', 'TRAIN-UPDATE', 'UPDATE-NOUPDATE', 'TRAIN-NonSwap'};
cmpT    = {t_primary,  t_sec,  t_tu,     t_tn};
cmpZ    = {z_primary,  z_sec,  z_tu,     z_tn};
cmpP    = {p_primary,  p_sec,  p_tu,     p_tn};
cmpPF   = {p_primary_fdr, p_sec_fdr, p_tu_fdr, p_tn_fdr};
cmpD    = {d_primary,  d_sec,  d_tu,     d_tn};
cmpN    = {n_primary,  n_sec,  n_tu,     n_tn};
cmpW    = {w_primary,  w_sec,  w_tu,     w_tn};
cmpWF   = {w_primary_fdr, w_sec_fdr, w_tu_fdr, w_tn_fdr};
cmpFWE  = {pfwe_primary,  pfwe_sec,  pfwe_tu,  pfwe_tn};
cmpZW   = {zw_primary, zw_sec, p_to_z(w_tu, t_tu), p_to_z(w_tn, t_tn)};
cmpZWF  = {zw_primary_fdr, zw_sec_fdr, zw_tu_fdr, zw_tn_fdr};

% ── Effect in the original units ─────────────────────────────────────────────
% t, z and Cohen's d are all standardised, so none of them say how large the
% activation difference actually is. mean_diff is the group mean of the paired
% difference in beta units, with the two condition means alongside it so the
% direction is unambiguous. mean_diff = mean_A - mean_B for the comparison as
% named, and its sign matches t.
cmpA    = {allTrain,  allTrain, allUpdate, allTrain};  % first-named condition
cmpB    = {allNo,     allUpdate, allNo,    allControl}; % second-named condition

cmpDiff = cell(1, numel(cmpName));
cmpSEM  = cell(1, numel(cmpName));
cmpMA   = cell(1, numel(cmpName));
cmpMB   = cell(1, numel(cmpName));

for c = 1:numel(cmpName)
    D = cmpA{c} - cmpB{c};                     % [nROI x nSubj], paired
    md = nan(nROIs,1); sd = nan(nROIs,1);
    ma = nan(nROIs,1); mb = nan(nROIs,1);
    for r = 1:nROIs
        d = D(r, :); d = d(~isnan(d));
        if ~isempty(d)
            md(r) = mean(d);
            sd(r) = std(d) / sqrt(numel(d));   % SEM of the paired difference
        end
        a = cmpA{c}(r, :);  ma(r) = mean(a(~isnan(a)));
        b = cmpB{c}(r, :);  mb(r) = mean(b(~isnan(b)));
    end
    cmpDiff{c} = md;  cmpSEM{c} = sd;  cmpMA{c} = ma;  cmpMB{c} = mb;
end

rowsOut = cell(nROIs * numel(cmpName), 17);
k = 0;
for c = 1:numel(cmpName)
    for r = 1:nROIs
        k = k + 1;
        rowsOut(k, :) = {cmpName{c}, roiNames{r}, cmpN{c}(r), ...
            cmpMA{c}(r), cmpMB{c}(r), cmpDiff{c}(r), cmpSEM{c}(r), ...
            cmpT{c}(r), cmpZ{c}(r), cmpP{c}(r), cmpPF{c}(r), cmpD{c}(r), ...
            cmpW{c}(r), cmpWF{c}(r), cmpZW{c}(r), cmpZWF{c}(r), cmpFWE{c}(r)};
    end
end
Tout = cell2table(rowsOut, 'VariableNames', ...
    {'comparison','roi','n','mean_condA','mean_condB','mean_diff','sem_diff', ...
     't','z','p_unc','p_fdr','cohen_d', ...
     'wilcoxon_p','wilcoxon_p_fdr','wilcoxon_z','wilcoxon_z_fdr','p_permFWE'});
csvFile = fullfile(outputDir, 'hippo_activation_group_notrain.csv');
writetable(Tout, csvFile);
fprintf('Saved: %s\n', csvFile);

if ~isempty(outl)
    outlFile = fullfile(outputDir, 'hippo_activation_outliers.csv');
    writetable(outl, outlFile);
    fprintf('Saved: %s  (%d flagged value(s), none excluded)\n', ...
        outlFile, height(outl));
end

%% -------------------------------------------------------------------------
%  EXCEL EXPORT — statistics for paper
%  Three sheets:
%    1. Primary      : TRAIN vs NOUPDATE
%    2. Secondary    : TRAIN vs UPDATE
%    3. Three-way    : TRAIN / UPDATE / NOUPDATE (all pairwise)
%% -------------------------------------------------------------------------

xlsFile = fullfile(outputDir, 'hippo_activation_statistics.xlsx');
if exist(xlsFile, 'file'); delete(xlsFile); end

% Helpers (operate on rows of condition matrices)
roi_mean = @(M, r) mean(M(r, ~isnan(M(r,:))));
roi_sem  = @(M, r) std(M(r,  ~isnan(M(r,:)))) / sqrt(sum(~isnan(M(r,:))));
pair_n   = @(A, B, r) sum(~isnan(A(r,:) - B(r,:)));   % N for paired test

% Effect in the original beta units. Note this is the mean of the PAIRED
% differences, not Mean_A minus Mean_B — identical when every subject has both
% values, but they diverge when one is missing, and the paired version is the
% one the t-test is actually based on.
pair_diff = @(A, B, r) mean_omit(A(r,:) - B(r,:));
pair_sem  = @(A, B, r) sem_omit( A(r,:) - B(r,:));

%% Sheet 1 — PRIMARY: TRAIN vs NOUPDATE
hdr1 = {'ROI', 'N', ...
         'Mean_TRAIN', 'SEM_TRAIN', 'Mean_NOUPDATE', 'SEM_NOUPDATE', ...
         'Mean_diff', 'SEM_diff', ...
         't', 'df', 'z', 'p_uncorr', 'z_FDR', 'p_FDR', 'Cohen_d', ...
         'Wilcoxon_p', 'Wilcoxon_p_FDR', 'p_permFWE'};
dat1 = cell(nROIs, numel(hdr1));
for r = 1:nROIs
    n = pair_n(allTrain, allNo, r);
    dat1(r,:) = { ...
        roiNames{r},                 n, ...
        roi_mean(allTrain, r),       roi_sem(allTrain, r), ...
        roi_mean(allNo,    r),       roi_sem(allNo,    r), ...
        pair_diff(allTrain, allNo, r), pair_sem(allTrain, allNo, r), ...
        t_primary(r),  n-1,  z_primary(r),  p_primary(r), ...
        z_primary_fdr(r), p_primary_fdr(r), ...
        d_primary(r),  w_primary(r), w_primary_fdr(r), pfwe_primary(r) };
end
writecell([hdr1; dat1], xlsFile, 'Sheet', 'Primary_TRAIN_vs_NOUPDATE');
fprintf('  Excel sheet 1: Primary_TRAIN_vs_NOUPDATE\n');

%% Sheet 2 — SECONDARY: TRAIN vs UPDATE
hdr2 = {'ROI', 'N', ...
         'Mean_TRAIN', 'SEM_TRAIN', 'Mean_UPDATE', 'SEM_UPDATE', ...
         'Mean_diff', 'SEM_diff', ...
         't', 'df', 'z', 'p_uncorr', 'p_FDR', 'Cohen_d', ...
         'Wilcoxon_p', 'Wilcoxon_p_FDR', 'p_permFWE'};
dat2 = cell(nROIs, numel(hdr2));
for r = 1:nROIs
    n = pair_n(allTrain, allUpdate, r);
    dat2(r,:) = { ...
        roiNames{r},             n, ...
        roi_mean(allTrain,  r),  roi_sem(allTrain,  r), ...
        roi_mean(allUpdate, r),  roi_sem(allUpdate, r), ...
        pair_diff(allTrain, allUpdate, r), pair_sem(allTrain, allUpdate, r), ...
        t_sec(r),  n-1,  z_sec(r),  p_sec(r), p_sec_fdr(r), ...
        d_sec(r),  w_sec(r), w_sec_fdr(r), pfwe_sec(r) };
end
writecell([hdr2; dat2], xlsFile, 'Sheet', 'Secondary_TRAIN_vs_UPDATE');
fprintf('  Excel sheet 2: Secondary_TRAIN_vs_UPDATE\n');

%% Sheet 3 — THREE-WAY: TRAIN / UPDATE / NOUPDATE
hdr3 = {'ROI', 'N', ...
         'Mean_TRAIN',   'SEM_TRAIN', ...
         'Mean_UPDATE',  'SEM_UPDATE', ...
         'Mean_NOUPDATE', 'SEM_NOUPDATE', ...
         'diff_TRAIN_UPDATE',  'sem_TRAIN_UPDATE', ...
         'diff_UPDATE_NOUPDATE', 'sem_UPDATE_NOUPDATE', ...
         'diff_TRAIN_NOUPDATE',  'sem_TRAIN_NOUPDATE', ...
         't_TRAIN_UPDATE',  'df_TRAIN_UPDATE',  'z_TRAIN_UPDATE',  'p_TRAIN_UPDATE',  'p_FDR_TRAIN_UPDATE',  'd_TRAIN_UPDATE',  'Wilcoxon_p_TRAIN_UPDATE',  'Wilcoxon_p_FDR_TRAIN_UPDATE',  'p_permFWE_TRAIN_UPDATE', ...
         't_UPDATE_NOUPDATE', 'df_UPDATE_NOUPDATE', 'z_UPDATE_NOUPDATE', 'p_UPDATE_NOUPDATE', 'p_FDR_UPDATE_NOUPDATE', 'd_UPDATE_NOUPDATE', 'Wilcoxon_p_UPDATE_NOUPDATE', 'Wilcoxon_p_FDR_UPDATE_NOUPDATE', 'p_permFWE_UPDATE_NOUPDATE', ...
         't_TRAIN_NOUPDATE',  'df_TRAIN_NOUPDATE',  'z_TRAIN_NOUPDATE',  'p_TRAIN_NOUPDATE',  'p_FDR_TRAIN_NOUPDATE',  'd_TRAIN_NOUPDATE',  'Wilcoxon_p_TRAIN_NOUPDATE',  'Wilcoxon_p_FDR_TRAIN_NOUPDATE',  'p_permFWE_TRAIN_NOUPDATE'};
dat3 = cell(nROIs, numel(hdr3));
for r = 1:nROIs
    % Locals renamed: n_tu / n_tn are per-ROI VECTORS built during the
    % three-way tests above, and assigning scalars here would silently
    % clobber them for anything downstream.
    nn_tu = pair_n(allTrain,  allUpdate, r);   % TRAIN-UPDATE    -> _sec
    nn_un = pair_n(allUpdate, allNo,      r);   % UPDATE-NOUPDATE -> _tu
    nn_tn = pair_n(allTrain,  allNo,      r);   % TRAIN-NOUPDATE  -> _primary
    dat3(r,:) = { ...
        roiNames{r},  max([nn_tu nn_un nn_tn]), ...
        roi_mean(allTrain,   r),  roi_sem(allTrain,   r), ...
        roi_mean(allUpdate,  r),  roi_sem(allUpdate,  r), ...
        roi_mean(allNo,      r),  roi_sem(allNo,      r), ...
        pair_diff(allTrain,  allUpdate, r), pair_sem(allTrain,  allUpdate, r), ...
        pair_diff(allUpdate, allNo,      r), pair_sem(allUpdate, allNo,      r), ...
        pair_diff(allTrain,  allNo,      r), pair_sem(allTrain,  allNo,      r), ...
        t_sec(r),     nn_tu-1,  z_sec(r),     p_sec(r),     p_sec_fdr(r),     d_sec(r),     w_sec(r),     w_sec_fdr(r),     pfwe_sec(r), ...
        t_tu(r),      nn_un-1,  z_tu(r),      p_tu(r),      p_tu_fdr(r),      d_tu(r),      w_tu(r),      w_tu_fdr(r),      pfwe_tu(r), ...
        t_primary(r), nn_tn-1,  z_primary(r), p_primary(r), p_primary_fdr(r), d_primary(r), w_primary(r), w_primary_fdr(r), pfwe_primary(r) };
end
writecell([hdr3; dat3], xlsFile, 'Sheet', 'Threeway_T_U_N');
fprintf('  Excel sheet 3: Threeway_T_U_N\n');

fprintf('Saved: %s\n', xlsFile);
fprintf('Done.\n');

end


%% =========================================================================
%  Local helpers
%% =========================================================================

function svgFile = save_fig_both(fig, pngFile, dpi)
% Write the same figure twice: a raster PNG and a true vector SVG.
%
% ContentType 'vector' is the part that matters. Without it exportgraphics
% rasterises the content into the SVG and the file is no better than the PNG,
% only larger. Resolution is meaningless for a vector target, so it is passed
% to the PNG only.
%
% The print(...,'-dsvg','-painters') fallback covers older MATLAB; -painters
% is what keeps that path vector as well.
[d, b] = fileparts(pngFile);
svgFile = fullfile(d, [b '.svg']);

exportgraphics(fig, pngFile, 'Resolution', dpi, 'BackgroundColor', 'white');
try
    exportgraphics(fig, svgFile, 'ContentType', 'vector', ...
        'BackgroundColor', 'white');
catch
    print(fig, svgFile, '-dsvg', '-painters');
end
end


function name = roi_display_name(abbr)
% Convert internal ROI abbreviation (e.g. 'rCA1_L') to a display name
% ('Left CA1').  Handles optional leading 'r', _L / _R suffix.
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

s = abbr;
if startsWith(s, 'r'); s = s(2:end); end   % strip leading 'r'

hem = '';
if endsWith(s, '_L'); hem = 'Left';  s = s(1:end-2);
elseif endsWith(s, '_R'); hem = 'Right'; s = s(1:end-2);
end
if endsWith(s, '_mask'); s = s(1:end-5); end

idx = find(strcmp(subfield_map(:,1), s), 1);
if ~isempty(idx)
    full = subfield_map{idx, 2};
else
    full = s;
end

if ~isempty(hem)
    name = [hem ' ' full];
else
    name = full;
end
end

function pfwe = maxstat_perm(D, t_obs, nPerm, seed)
% Max-statistic sign-flip permutation, family-wise error corrected.
%
% D     [nROI x nSubj] paired differences (condition A minus condition B)
% t_obs [nROI x 1]     observed t-statistics
% pfwe  [nROI x 1]     FWE-corrected p-values
%
% Under the null the paired difference is symmetric about zero, so each
% subject's SIGN is exchangeable — for within-subject data, flipping the sign
% of the difference is exactly equivalent to swapping the condition labels.
%
% Two details make this a valid correction rather than a re-test:
%
%   1. The same sign-flip is applied to EVERY ROI within a permutation. That
%      preserves the correlation between subfields, so the null reflects the
%      dependence actually present in the data instead of assuming
%      independence.
%
%   2. The statistic recorded per permutation is the MAXIMUM |t| across ROIs.
%      Comparing each observed |t| to the distribution of that maximum is what
%      accounts for having examined all the ROIs. Building a null per region
%      instead would ignore the selection entirely.
%
% Subjects missing a value in any ROI are dropped, so every ROI is permuted on
% the same subjects — a permutation has to flip a consistent set of signs.

nROI = size(D, 1);
pfwe = nan(nROI, 1);

% Complete cases only: one sign-flip must apply across all ROIs at once
good = all(~isnan(D), 1);
D    = D(:, good);
n    = sum(good);
if n < 3 || nROI == 0; return; end

rng(seed, 'twister');

% Observed statistic, recomputed here so it is guaranteed to match the null's
% definition rather than relying on how t_obs was produced upstream
tObs = row_t(D);

maxNull = nan(nPerm, 1);
for p = 1:nPerm
    s  = sign(rand(1, n) - 0.5);      % one flip vector, shared by all ROIs
    s(s == 0) = 1;
    tp = row_t(D .* s);
    maxNull(p) = max(abs(tp));
end

% +1 in numerator and denominator: the observed data is itself one of the
% possible sign-flips, which keeps the test exact and avoids p = 0
for r = 1:nROI
    if isnan(tObs(r)); continue; end
    pfwe(r) = (1 + sum(maxNull >= abs(tObs(r)))) / (nPerm + 1);
end

% If the caller's t differs materially from the recomputed one, the two were
% built on different subject sets — worth knowing about.
if ~isempty(t_obs)
    dmax = max(abs(tObs(:) - t_obs(:)), [], 'omitnan');
    if dmax > 0.05
        warning(['Permutation t differs from the reported t by up to %.3f. ' ...
                 'The permutation uses complete cases across all ROIs, whereas ' ...
                 'the reported t uses each ROI''s own available subjects.'], dmax);
    end
end
end


function t = row_t(D)
% One-sample t against zero, per row.
n  = size(D, 2);
mu = mean(D, 2);
sd = std(D, 0, 2);
t  = mu ./ (sd ./ sqrt(n));
t(sd == 0) = 0;
end


function m = mean_omit(v)
% Mean of the paired differences, ignoring subjects missing either condition.
v = v(~isnan(v));
if isempty(v); m = NaN; else; m = mean(v); end
end


function s = sem_omit(v)
% Standard error of the paired differences.
v = v(~isnan(v));
if numel(v) < 2; s = NaN; else; s = std(v) / sqrt(numel(v)); end
end


function T = report_outliers(diffs, roiNames, subLabels, thr)
% Flag extreme per-subject values in each paired difference. Reporting only.
%
% Robust z = 0.6745 * (x - median) / MAD, computed across subjects within each
% ROI. The 0.6745 scaling makes it comparable to a conventional z for normally
% distributed data. Median and MAD are used so a single extreme value cannot
% inflate the reference it is measured against — with a mean and SD, one
% outlier raises the SD enough to hide itself.
%
% |z| > 3.5 is the usual convention. It is a flag for inspection, not a
% deletion criterion.

fprintf('--- Outlier report (robust |z| > %.1f, reporting only) ---\n', thr);

cmpNames = fieldnames(diffs);
rows = {};

for c = 1:numel(cmpNames)
    D = diffs.(cmpNames{c});
    if isempty(D); continue; end

    med = median(D, 2, 'omitnan');
    mad = median(abs(D - med), 2, 'omitnan');

    Z = nan(size(D));
    ok = mad > 0;
    Z(ok, :) = 0.6745 * (D(ok, :) - med(ok)) ./ mad(ok);

    [ri, si] = find(abs(Z) > thr);
    for k = 1:numel(ri)
        rows(end+1, :) = {cmpNames{c}, roiNames{ri(k)}, subLabels{si(k)}, ...
                          D(ri(k), si(k)), Z(ri(k), si(k))}; %#ok<AGROW>
    end

    if isempty(ri)
        fprintf('  %-24s none\n', cmpNames{c});
    else
        fprintf('  %-24s %d flagged\n', cmpNames{c}, numel(ri));
        for k = 1:numel(ri)
            fprintf('      %-12s %-12s  value %+8.4f   z %+6.1f\n', ...
                roiNames{ri(k)}, subLabels{si(k)}, ...
                D(ri(k), si(k)), Z(ri(k), si(k)));
        end
    end
end

if isempty(rows)
    T = table();
    fprintf('\n  No extreme values.\n\n');
    return;
end

T = cell2table(rows, 'VariableNames', ...
    {'comparison','roi','subject','value','robust_z'});

% A subject appearing repeatedly is the informative case: a one-off is usually
% noise, whereas the same subject across many ROIs points at something
% systematic — most often a misplaced mask rather than a statistical outlier.
subs = T.subject;
if ~iscell(subs); subs = cellstr(subs); end
u = unique(subs);
cnt = cellfun(@(s) sum(strcmp(subs, s)), u);
[cnt, ord] = sort(cnt, 'descend');
u = u(ord);

fprintf('\n  Flags per subject:\n');
for k = 1:numel(u)
    marker = '';
    if cnt(k) >= 4; marker = '   <- systematic, check the ROI placement'; end
    fprintf('    %-12s %d%s\n', u{k}, cnt(k), marker);
end

fprintf(['\n  Nothing has been excluded. Cross-check any repeatedly flagged\n' ...
         '  subject against check_roi_placement — if their masks are misplaced,\n' ...
         '  this is a bad mask rather than a statistical outlier, and the fix is\n' ...
         '  upstream.\n\n']);
end


function [keptNames, keepIdx] = filter_rois(roiNames, wanted)
% Restrict to `wanted`, in the order given there rather than the order the
% subject files happen to use, so tables are consistent across runs.
%
% Matching is exact first, then falls back to ignoring a trailing '_mask' and
% a leading 'r' (reslice prefix). Anything requested but absent is reported
% rather than dropped silently.

norm = @(s) regexprep(regexprep(lower(strtrim(s)), '_mask$', ''), '^r(?=[a-z])', '');
have = cellfun(norm, roiNames(:)', 'UniformOutput', false);

keepIdx   = [];
keptNames = {};
missing   = {};

for k = 1:numel(wanted)
    j = find(strcmp(have, norm(wanted{k})), 1);
    if isempty(j)
        missing{end+1} = wanted{k}; %#ok<AGROW>
    else
        keepIdx(end+1)   = j;             %#ok<AGROW>
        keptNames{end+1} = roiNames{j};   %#ok<AGROW>
    end
end

fprintf('ROIs entering the analysis (%d of %d requested):\n  %s\n', ...
    numel(keptNames), numel(wanted), strjoin(keptNames, ', '));

if ~isempty(missing)
    warning(['%d requested ROI(s) not found and therefore NOT tested: %s\n' ...
             '  Available: %s'], numel(missing), strjoin(missing, ', '), ...
             strjoin(roiNames, ', '));
end

assert(~isempty(keepIdx), 'None of the requested ROIs were found.');
end


function z = p_to_z(p, signSource)
% Two-tailed p-value to the signed normal deviate with the same p.
%
%   p = 2 * (1 - Phi(|z|))   =>   |z| = sqrt(2) * erfinv(1 - p)
%
% erfinv is base MATLAB, so no Statistics Toolbox is needed — consistent with
% tcdf_approx and wilcoxon_signedrank below. The sign comes from the
% t-statistic, so direction is preserved.
%
% p is floored at 1e-16 (Z ~ 8.2); below that erfinv(1-p) hits the limits of
% double precision, and a Z above 8 is not meaningful to report anyway.

z  = nan(size(p));
ok = ~isnan(p) & ~isnan(signSource);
if ~any(ok(:)); return; end

pc = min(max(p(ok), 1e-16), 1);
sg = sign(signSource(ok));
sg(sg == 0) = 1;                 % exactly-zero effect counts as positive
z(ok) = sg .* sqrt(2) .* erfinv(1 - pc);
end


function p = fdr_bh(pvals)
p    = nan(size(pvals));
idx  = find(~isnan(pvals));
pv   = pvals(idx);
n    = numel(pv);
[sp, si] = sort(pv);
rank = (1:n)';
bh   = sp .* n ./ rank;
for i = n-1:-1:1
    bh(i) = min(bh(i), bh(i+1));
end
bh  = min(bh, 1);
adj = nan(n, 1);
adj(si) = bh;
p(idx)  = adj;
end

function p = wilcoxon_signedrank(x)
x = x(x ~= 0 & ~isnan(x));
n = numel(x);
if n == 0; p = NaN; return; end
ranks  = tiedrank_local(abs(x));
Wplus  = sum(ranks(x > 0));
Wminus = sum(ranks(x < 0));
W      = min(Wplus, Wminus);
mu_W   = n*(n+1)/4;
sig_W  = sqrt(n*(n+1)*(2*n+1)/24);
z      = (W - mu_W) / sig_W;
p      = 2 * (1 - normcdf_approx(abs(z)));
end

function p = tcdf_approx(t, df)
x = df / (df + t^2);
p = 1 - 0.5 * betainc(x, df/2, 0.5);
end

function p = normcdf_approx(z)
p = 0.5 * (1 + erf(z / sqrt(2)));
end

function r = tiedrank_local(x)
n = numel(x);
[~, si] = sort(x);
r = zeros(n, 1);
i = 1;
while i <= n
    j = i;
    while j < n && x(si(j+1)) == x(si(i)); j = j+1; end
    r(si(i:j)) = mean(i:j);
    i = j+1;
end
end

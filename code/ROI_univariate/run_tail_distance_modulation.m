function T = run_tail_distance_modulation(bidsPath, varargin)
% RUN_TAIL_DISTANCE_MODULATION  Do bilateral hippocampal tail betas at swap
% events scale with the distance between the swapped items?
%
% For every correct UPDATE (swap) trial, the single-trial beta in each tail ROI
% is regressed on the trial's distance value. That gives one slope per subject
% per ROI, tested against zero at the group level, plus a mixed-effects model
% over all trials with subject-level random slopes.
%
% -------------------------------------------------------------------------
% WHERE THE DISTANCE COMES FROM
% -------------------------------------------------------------------------
% The columns grid_distance and same_row of the cleaned trial table
% (derivatives/trials/<sub>/<sub>_trials.tsv), carried into trialInfo and from
% there into the single-trial beta files. clean_behavior.py takes
% Grid_Distance from subject_<id>_<cat>_swap_pairs.csv, matched to its swap
% trial, and checks it against the item positions: it is the Manhattan
% distance between the two swapped items on the 2x5 grid (0-indexed positions
% 0-9). same_row = 1 when the item stayed in its grid row. Grid_Distance == 0
% marks a retry or aborted swap and is dropped by default.
%
% Nothing here reads the raw behavioural files any more; the earlier joins on
% flip_time are done once, in the cleaning script.
%
% -------------------------------------------------------------------------
% WHAT IS TESTED
% -------------------------------------------------------------------------
% Per subject and ROI: OLS slope of beta on distance across that subject's
% correct UPDATE trials, then a one-sample t-test on the slopes. Reported
% alongside a mixed model,
%
%   beta ~ distance + (1 + distance | subject)
%
% fitted on within-subject centred data. The two answer the same question and
% disagreeing would mean the slopes are driven by a few subjects.
%
% Bilateral tail is analysed as the mean of left and right, and each side is
% reported separately so the average is not hiding an asymmetry.
%
% USAGE
%   run_tail_distance_modulation(bids)
%   run_tail_distance_modulation(bids, 'profileOnly', true)   % check coverage
%   run_tail_distance_modulation(bids, 'exclude', {'sub-jc47'})
%
% Daniel Janko, 2026

%% ── Config ───────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'bidsPath',    @(x) ischar(x)||isstring(x));
% Distance comes from trialInfo.grid_distance / same_row (cleaned trial table).
addParameter(p, 'dropZeroDist',true, @islogical);   % Grid_Distance == 0 = retry
addParameter(p, 'rois',        {'Tail_L','Tail_R'}, @iscell);
addParameter(p, 'betaFiles',   {'roi_singletrial_betas.mat', ...
                                'roi_singletrial_rois_coreg.mat', ...
                                'roi_betas.mat'}, @iscell);
% Subjects to drop, e.g. {'sub-jc47'}. Accepts the label with or without the
% 'sub-' prefix. Excluded subjects are named in the console and recorded in
% the Metadata sheet, and every output file gets an '_excl' suffix so the
% full-sample results are never silently overwritten.
%
% Use this for a data-quality reason you can state - a bad mask, a failed
% registration, an ROI with almost no voxels - not because a subject's value
% is inconvenient. An exclusion chosen after seeing that it helps the p-value
% is not a defensible exclusion, so decide from the mask and then re-run.
addParameter(p, 'exclude',     {},   @(x) iscell(x)||ischar(x)||isstring(x));
addParameter(p, 'correctOnly', true, @islogical);
addParameter(p, 'minTrials',   8,    @isnumeric);
% Random-effects structure for the mixed model.
%   'intercept' -> beta ~ distance + (1 | participant)
%   'slope'     -> beta ~ distance + (1 + distance | participant)
% Intercept-only is simpler and always converges, but it assumes every
% subject has the same distance slope. When they do not, the fixed effect's
% standard error is too small and the p-value too liberal - see the note
% printed when this option is used. The per-subject t-test above is unaffected
% either way, so the two together show whether it matters here.
% Minimum trials per (distance x row-type) cell for that cell to contribute
% to the distance-matched contrast. A cell built from one or two trials gives
% a very noisy difference, and because the matched estimate weights every
% distance level equally, such cells can move the result on their own.
addParameter(p, 'minCell',     3,    @isnumeric);
% Print the robustness diagnostics: per-cell trial counts, leave-one-out,
% robust z and Wilcoxon for every contrast. Off by default so the console
% shows the results table only. Everything is still computed - the option
% controls printing, not the analysis.
addParameter(p, 'diagnostics', false, @islogical);
addParameter(p, 'ranef',       'intercept', ...
                               @(x) any(strcmpi(x,{'intercept','slope'})));
addParameter(p, 'profileOnly', false,@islogical);
addParameter(p, 'outputDir',   '',   @(x) ischar(x)||isstring(x));
parse(p, bidsPath, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);

outputDir = char(opt.outputDir);
if isempty(outputDir)
    outputDir = fullfile(bidsPath,'derivatives','tail_distance_modulation');
end
if ~exist(outputDir,'dir'); mkdir(outputDir); end

fprintf('=== Tail betas vs distance between swapped items ===\n');
fprintf('distance     : Grid_Distance from swap_pairs.csv\n');
fprintf('ROIs         : %s\n', strjoin(opt.rois, ', '));
fprintf('trials       : correct UPDATE%s\n\n', ...
    ternary(opt.correctOnly,'', ' (accuracy filter off)'));

%% ── Subjects ─────────────────────────────────────────────────────────────
subDirs = dir(fullfile(bidsPath,'derivatives','roi_betas','sub-*'));
subDirs = subDirs([subDirs.isdir]);
bogus = cellfun(@(n) strcmp(n,'sub-') || strcmpi(n,'sub-participant_id'), {subDirs.name});
subDirs = subDirs(~bogus);
assert(~isempty(subDirs), 'No subject folders under derivatives/roi_betas.');

% Normalise the exclusion list to 'sub-xxxx' so either spelling works.
excl = opt.exclude;
if ~iscell(excl); excl = {char(excl)}; end
excl = cellfun(@(s) char(s), excl, 'UniformOutput', false);
excl = excl(~cellfun(@isempty, excl));
excl = cellfun(@(s) ternary(startsWith(s,'sub-'), s, ['sub-' s]), ...
               excl, 'UniformOutput', false);
if ~isempty(excl)
    keep = ~ismember({subDirs.name}, excl);
    missing = excl(~ismember(excl, {subDirs.name}));
    if ~isempty(missing)
        warning('Exclusion list names subjects with no folder: %s', ...
            strjoin(missing, ', '));
    end
    fprintf('EXCLUDED     : %s (%d of %d subject folders)\n', ...
        strjoin(excl, ', '), sum(~keep), numel(subDirs));
    subDirs = subDirs(keep);
    assert(~isempty(subDirs), 'Every subject was excluded.');
end
% Suffix so an exclusion run cannot overwrite the full-sample outputs.
tag = ''; if ~isempty(excl); tag = '_excl'; end

%% ── Distance source ──────────────────────────────────────────────────────
% Grid_Distance is read from subject_<id>_<cat>_swap_pairs.csv, where it is
% already stored per swap. Verified against the positions in
% data_selection.csv: it is the Manhattan distance between the two swapped
% items on a 2x5 grid with 0-indexed positions 0-9, reproduced in 99.2% of
% 1584 swaps across all subjects.
%
% Trials are joined to the imaging data on stimulus category and flip_time,
% and the match rate is printed per subject so a join failure is visible
% rather than silently shrinking the sample.

%% ── Gather trials ────────────────────────────────────────────────────────
rows = {};   % subject, roi, beta, distance
nNoFile = 0; nNoRoi = 0; nUsed = 0;

usedS = {}; skipS = {}; skipWhy = {};
for s = 1:numel(subDirs)
    subLabel = subDirs(s).name;
    try
        [series, ti] = load_fb_series(subDirs(s).folder, subLabel, opt.betaFiles);
    catch ME
        fprintf('  %-12s could not read betas (%s)\n', subLabel, ME.message);
        skipS{end+1} = subLabel; skipWhy{end+1} = ['beta file unreadable: ' ME.message]; %#ok<AGROW>
        nNoFile = nNoFile + 1; continue;
    end
    if isempty(series)
        fprintf('  %-12s no single-trial betas\n', subLabel);
        skipS{end+1} = subLabel; skipWhy{end+1} = 'no single-trial ROI betas'; %#ok<AGROW>
        nNoFile = nNoFile + 1; continue;
    end
    names = {series.name};

    req = {'run','run_trial_idx','trial_type'};
    miss = req(~isfield(ti, req));
    if ~isempty(miss)
        fprintf('  %-12s trialInfo lacks %s\n', subLabel, strjoin(miss,', '));
        skipS{end+1} = subLabel; skipWhy{end+1} = ['trialInfo lacks ' strjoin(miss,', ')]; %#ok<AGROW>
        nNoRoi = nNoRoi + 1; continue;
    end

    if ~isfield(ti, 'grid_distance')
        fprintf('  %-12s trialInfo has no grid_distance\n', subLabel);
        skipS{end+1} = subLabel; %#ok<AGROW>
        skipWhy{end+1} = 'trialInfo has no grid_distance (rebuild trial_info from the cleaned trial table)'; %#ok<AGROW>
        nNoRoi = nNoRoi + 1; continue;
    end
    dist = double(ti.grid_distance(:));
    if opt.dropZeroDist; dist(dist == 0) = NaN; end
    srow = nan(size(dist));
    if isfield(ti, 'same_row'); srow = double(ti.same_row(:)); end
    isUpd = strcmp(ti.trial_type(:), 'UPDATE');
    mrate = mean(~isnan(dist(isUpd)));
    if all(isnan(dist))
        fprintf('  %-12s no swap distance in trialInfo\n', subLabel);
        skipS{end+1} = subLabel; skipWhy{end+1} = 'no swap distance in trialInfo'; %#ok<AGROW>
        nNoRoi = nNoRoi + 1; continue;
    end

    sel = strcmp(ti.trial_type(:), 'UPDATE') & ~isnan(dist);
    if opt.correctOnly && isfield(ti,'accuracy')
        acc = ti.accuracy(:);
        sel = sel & (acc == 1 | isnan(acc));
    end

    nAdded = 0;
    for r = 1:numel(opt.rois)
        iR = find_roi(names, opt.rois{r});
        if isempty(iR); continue; end
        b  = series(iR).beta(:);
        ok = sel & ~isnan(b) & b ~= 0;
        if sum(ok) < opt.minTrials; continue; end
        for k = find(ok)'
            rows(end+1,:) = {subLabel, opt.rois{r}, b(k), dist(k), srow(k)}; %#ok<AGROW>
        end
        nAdded = nAdded + sum(ok);
    end

    if nAdded == 0
        fprintf('  %-12s no usable trials. ROIs available: %s\n', ...
            subLabel, strjoin(names, ', '));
        skipS{end+1} = subLabel; %#ok<AGROW>
        skipWhy{end+1} = sprintf('fewer than %d usable UPDATE trials in %s', ...
            opt.minTrials, strjoin(opt.rois, '/')); %#ok<AGROW>
        nNoRoi = nNoRoi + 1;
    else
        usedS{end+1} = subLabel; %#ok<AGROW>
        nUsed = nUsed + 1;
        fprintf('  %-12s %4d ROI-trials | %4.0f%% of swap trials matched a distance\n', ...
            subLabel, nAdded, 100*mrate);
    end
end

fprintf('\nSubjects used %d | no betas %d | no ROI/trials %d\n', ...
    nUsed, nNoFile, nNoRoi);
mega_subject_report(fullfile(outputDir, 'subjects.tsv'), bidsPath, usedS, skipS, skipWhy);
if opt.profileOnly
    fprintf('profileOnly - stopping before the analysis (coverage above).\n');
    T = table(); return;
end
assert(~isempty(rows), 'No trials collected.');

D = cell2table(rows, 'VariableNames', ...
    {'participant','roi','beta','distance','same_row'});

% Bilateral tail: mean of left and right per trial, added as its own "ROI" so
% it flows through the same tests. Trials present in only one side are kept
% with that side's value, since dropping them would bias toward subjects with
% complete coverage.
D = add_bilateral(D, opt.rois, 'Tail_bilateral');

%% ── Per-subject slopes, then a group test ────────────────────────────────
roiList = unique(D.roi, 'stable');
res = {};

fprintf('\n--- Slope of beta on distance ---\n');
fprintf('LME random effects: %s\n', ...
    ternary(strcmpi(opt.ranef,'slope'), ...
            '(1 + distance | participant)', '(1 | participant)'));
if ~strcmpi(opt.ranef,'slope')
    fprintf(['  Random slopes omitted. If subjects differ in their distance\n' ...
             '  slope, p_LME is anti-conservative; the per-subject t-test in\n' ...
             '  the same table is not, so compare the two.\n']);
end
% p_wsr is the Wilcoxon signed-rank test on the same per-subject values as the
% t-test. It asks whether the values are symmetrically distributed about zero
% using only their signs and ranks, so a single extreme subject contributes no
% more than the next-largest one. Reported next to p rather than instead of it:
% when the two agree the effect does not depend on the normality assumption,
% and when they disagree the t-test is being carried by the tail of the
% distribution. It is less powerful than the t-test when the data really are
% normal, and returns NaN below 5 non-zero values.
fprintf('%-18s %5s %7s %11s %8s %9s %9s %8s %8s %9s %9s\n', ...
    'ROI','nSub','nTrial','mean slope','t','p','p_wsr', ...
    'mean r','t_r','p_r','p_LME');

for r = 1:numel(roiList)
    S = D(strcmp(D.roi, roiList{r}), :);
    subs = unique(S.participant, 'stable');
    sl = nan(numel(subs),1);
    rz = nan(numel(subs),1);   % Fisher z of the within-subject correlation
    for q = 1:numel(subs)
        m = strcmp(S.participant, subs{q});
        x = S.distance(m); y = S.beta(m);
        if numel(x) < opt.minTrials || std(x) == 0 || std(y) == 0; continue; end
        bq = polyfit(x, y, 1);
        sl(q) = bq(1);
        % Simple Pearson correlation within subject. Unlike the slope it is
        % unit-free, so subjects with larger beta variance do not dominate
        % the group mean. Fisher z before averaging, because r is bounded and
        % its sampling distribution is skewed away from zero.
        rr = corr(x, y);
        if ~isnan(rr); rz(q) = atanh(min(max(rr,-0.999),0.999)); end
    end
    v = sl(~isnan(sl));
    if numel(v) < 3
        fprintf('%-18s  too few subjects with an estimable slope\n', roiList{r});
        continue;
    end
    tv = mean(v)/(std(v)/sqrt(numel(v)));
    pv = 2*(1 - tcdf_local(abs(tv), numel(v)-1));
    pW = wilcoxon_signed(v);

    % Correlation route: one-sample t on the Fisher z values, then back to r
    % for reporting. tanh of the mean z is the conventional summary; it is
    % not the mean of the r values and will sit slightly further from zero.
    vz = rz(~isnan(rz));
    rBar = NaN; tR = NaN; pR = NaN;
    if numel(vz) >= 3 && std(vz) > 0
        tR   = mean(vz)/(std(vz)/sqrt(numel(vz)));
        pR   = 2*(1 - tcdf_local(abs(tR), numel(vz)-1));
        rBar = tanh(mean(vz));
    end

    % Mixed model on within-subject centred data, so between-subject
    % differences in mean beta and mean distance cannot create a slope.
    pLME = NaN; bLME = NaN;
    try
        S2 = S;
        for q = 1:numel(subs)
            m = strcmp(S2.participant, subs{q});
            S2.beta(m)     = S2.beta(m)     - mean(S2.beta(m));
            S2.distance(m) = S2.distance(m) - mean(S2.distance(m));
        end
        S2.participant = categorical(S2.participant);
        if strcmpi(opt.ranef,'slope')
            form = 'beta ~ distance + (1 + distance | participant)';
        else
            form = 'beta ~ distance + (1 | participant)';
        end
        lme  = fitlme(S2, form);
        bLME = lme.Coefficients.Estimate(2);
        pLME = lme.Coefficients.pValue(2);
    catch ME
        warning('%s: LME failed (%s).', roiList{r}, ME.message);
    end

    fprintf('%-18s %5d %7d %+11.4f %8.2f %9.4f %9.4f %+8.3f %8.2f %9.4f %9.4f\n', ...
        roiList{r}, numel(v), height(S), mean(v), tv, pv, pW, ...
        rBar, tR, pR, pLME);
    res(end+1,:) = {roiList{r}, numel(v), height(S), mean(v), ...
                    std(v)/sqrt(numel(v)), tv, numel(v)-1, pv, pW, ...
                    rBar, tR, pR, bLME, pLME}; %#ok<AGROW>

    plot_roi(S, sl, subs, roiList{r}, outputDir, tag);
end

%% ── Within-row vs between-row swaps ──────────────────────────────────────
% Positions 0-4 are the top row of the 2x5 grid, 5-9 the bottom. A swap is
% within-row when both items sat in the same row, between-row when it crossed
% rows.
%
% THE CONFOUND: on this grid, Manhattan distance = |row difference| +
% |column difference|. A between-row swap therefore carries +1 distance for
% free, so between-row swaps are on average farther apart. Comparing the two
% conditions raw would partly re-test distance. Both are reported:
%   raw            - all trials, distance unequal between conditions
%   distance-matched - only distances present in BOTH conditions, and within
%                      each distance the two conditions are compared, then
%                      averaged. Distances 1-4 occur in both; 5 is
%                      between-row only and drops out.
fprintf('\n--- Within-row vs between-row swaps ---\n');
if ~ismember('same_row', D.Properties.VariableNames) || all(isnan(D.same_row))
    fprintf('  same_row could not be recovered - skipped\n');
    rowRes = {};
else
    dd = D(~isnan(D.same_row), :);
    fprintf('  trials: %d within-row, %d between-row\n', ...
        sum(dd.same_row==1), sum(dd.same_row==0));
    fprintf('  mean distance: within %.2f, between %.2f\n', ...
        mean(dd.distance(dd.same_row==1)), mean(dd.distance(dd.same_row==0)));

    % ---- Cell counts feeding the matched contrast -----------------------
    % Printed before the test, because the matched estimate is only as stable
    % as its thinnest cells. Shown with 'diagnostics'.
    if opt.diagnostics
        S0 = dd(strcmp(dd.roi, roiList{1}), :);
        subs0 = unique(S0.participant, 'stable');
        dLev = sort(unique(S0.distance(~isnan(S0.distance))))';
        fprintf('\n  Trials per subject in each distance x row-type cell (%s):\n', ...
            roiList{1});
        fprintf('  %-9s', 'distance');
        for dv = dLev; fprintf(' %10d', dv); end
        fprintf('\n');
        for cond = [1 0]
            fprintf('  %-9s', ternary(cond==1,'within','between'));
            for dv = dLev
                cnt = zeros(numel(subs0),1);
                for q = 1:numel(subs0)
                    cnt(q) = sum(strcmp(S0.participant,subs0{q}) & ...
                                 S0.same_row==cond & S0.distance==dv);
                end
                fprintf(' %4.1f(%2d-%2d)', mean(cnt), min(cnt), max(cnt));
            end
            fprintf('\n');
        end
        nUsable = 0; nTotal = 0;
        for q = 1:numel(subs0)
            for dv = dLev
                a = sum(strcmp(S0.participant,subs0{q}) & S0.same_row==1 & S0.distance==dv);
                b = sum(strcmp(S0.participant,subs0{q}) & S0.same_row==0 & S0.distance==dv);
                nTotal = nTotal + 1;
                if a >= opt.minCell && b >= opt.minCell; nUsable = nUsable + 1; end
            end
        end
        fprintf(['  cells with >= %d trials in BOTH conditions: %d of %d ' ...
                 '(subject x distance)\n'], opt.minCell, nUsable, nTotal);
        fprintf('  mean (min-max) trials per subject per cell shown above.\n');
    end

    fprintf('\n%-18s %5s %10s %10s %10s %8s %9s %9s %10s %9s %9s %6s\n', ...
        'ROI','nSub','within','between','diff','t','p','p_wsr', ...
        'diff_mtch','p_mtch','p_wsr_m','nCell');
    rowRes = {};
    perSubj = struct();   % kept so the L-vs-R interaction can be formed below
    for r = 1:numel(roiList)
        S = dd(strcmp(dd.roi, roiList{r}), :);
        subs = unique(S.participant, 'stable');
        mW = nan(numel(subs),1); mB = nan(numel(subs),1); mD = nan(numel(subs),1);
        nCellUsed = 0;
        for q = 1:numel(subs)
            m = strcmp(S.participant, subs{q});
            w = S.beta(m & S.same_row==1);
            b = S.beta(m & S.same_row==0);
            if numel(w) >= 3 && numel(b) >= 3
                mW(q) = mean(w); mB(q) = mean(b);
            end
            % Distance-matched: within each distance level present in both
            % conditions for this subject, take the difference of means, then
            % average those differences. Removes the built-in distance offset.
            dl = unique(S.distance(m));
            dif = [];
            for dv = dl(:)'
                ww = S.beta(m & S.same_row==1 & S.distance==dv);
                bb = S.beta(m & S.same_row==0 & S.distance==dv);
                % Both cells must clear minCell. Requiring only "non-empty"
                % lets a single trial define a distance level's difference.
                if numel(ww) >= opt.minCell && numel(bb) >= opt.minCell
                    dif(end+1) = mean(ww) - mean(bb); %#ok<AGROW>
                    nCellUsed = nCellUsed + 1;
                end
            end
            if ~isempty(dif); mD(q) = mean(dif); end
        end
        okp = ~isnan(mW) & ~isnan(mB);
        if sum(okp) < 3
            fprintf('%-18s  too few subjects with both conditions\n', roiList{r});
            continue;
        end
        dv1 = mW(okp) - mB(okp);
        t1  = mean(dv1)/(std(dv1)/sqrt(numel(dv1)));
        p1  = 2*(1 - tcdf_local(abs(t1), numel(dv1)-1));
        w1  = wilcoxon_signed(dv1);

        vD = mD(~isnan(mD)); t2 = NaN; p2 = NaN; m2 = NaN; w2 = NaN;
        if numel(vD) >= 3 && std(vD) > 0
            t2 = mean(vD)/(std(vD)/sqrt(numel(vD)));
            p2 = 2*(1 - tcdf_local(abs(t2), numel(vD)-1));
            m2 = mean(vD);
            w2 = wilcoxon_signed(vD);
        end

        fprintf(['%-18s %5d %+10.4f %+10.4f %+10.4f %8.2f %9.4f %9.4f ' ...
                 '%+10.4f %9.4f %9.4f %6d\n'], ...
            roiList{r}, sum(okp), mean(mW(okp)), mean(mB(okp)), mean(dv1), ...
            t1, p1, w1, m2, p2, w2, nCellUsed);
        rowRes(end+1,:) = {roiList{r}, sum(okp), mean(mW(okp)), mean(mB(okp)), ...
            mean(dv1), t1, numel(dv1)-1, p1, w1, m2, t2, p2, w2, ...
            numel(vD), nCellUsed, opt.minCell}; %#ok<AGROW>

        % Store per-subject contrasts, keyed by subject, so left and right can
        % be paired subject-wise for the interaction test.
        fld = matlab.lang.makeValidName(roiList{r});
        perSubj.(fld).subs    = subs;
        perSubj.(fld).raw     = mW - mB;   % NaN where a subject lacks a side
        perSubj.(fld).matched = mD;

        plot_rowtype(S, mW(okp), mB(okp), roiList{r}, outputDir, tag);

        % Is one subject carrying this? Leave-one-out and a rank test.
        if opt.diagnostics
            influence_report(dv1, subs(okp), sprintf('%s raw', roiList{r}));
            if numel(vD) >= 3
                influence_report(vD, subs(~isnan(mD)), ...
                    sprintf('%s matched', roiList{r}));
            end
        end
    end

    %% ── Left vs right: is the row effect lateralised? ────────────────────
    % "Significant on the right, not on the left" is not evidence of a
    % hemispheric difference - that compares two p-values rather than testing
    % the difference. The test is the paired difference of differences:
    %
    %   per subject:  (within - between)_R  -  (within - between)_L
    %
    % on subjects who contribute both sides, tested against zero.
    fL = matlab.lang.makeValidName('Tail_L');
    fR = matlab.lang.makeValidName('Tail_R');
    if isfield(perSubj, fL) && isfield(perSubj, fR)
        fprintf('\n  --- Lateralisation: right minus left row effect ---\n');
        for which = {'raw','matched'}
            w = which{1};
            [cs, iL, iR] = intersect(perSubj.(fL).subs, perSubj.(fR).subs, 'stable');
            dL = perSubj.(fL).(w)(iL);
            dR = perSubj.(fR).(w)(iR);
            ok = ~isnan(dL) & ~isnan(dR);
            if sum(ok) < 3
                fprintf('    %-8s too few subjects with both sides\n', w); continue;
            end
            di = dR(ok) - dL(ok);
            ti_ = mean(di)/(std(di)/sqrt(numel(di)));
            pi_ = 2*(1 - tcdf_local(abs(ti_), numel(di)-1));
            wi_ = wilcoxon_signed(di);
            fprintf(['    %-8s n=%d  left %+.4f  right %+.4f  R-L %+.4f  ' ...
                     't(%d)=%.2f  p=%.4f  p_wsr=%.4f\n'], ...
                w, sum(ok), mean(dL(ok)), mean(dR(ok)), mean(di), ...
                numel(di)-1, ti_, pi_, wi_);
            if opt.diagnostics
                influence_report(di, cs(ok), sprintf('R-L %s', w));
            end
            rowRes(end+1,:) = {sprintf('Lateralisation_%s', w), sum(ok), ...
                mean(dL(ok)), mean(dR(ok)), mean(di), ti_, numel(di)-1, pi_, ...
                wi_, NaN, NaN, NaN, NaN, sum(ok), NaN, opt.minCell}; %#ok<AGROW>
        end
        if opt.diagnostics
            fprintf(['\n    A row effect that is genuinely right-lateralised ' ...
                     'needs this contrast\n    to be significant, not just ' ...
                     'the right tail on its own.\n']);
        end
    end

    if opt.diagnostics
        fprintf(['\n  "diff" is within minus between, raw. "diff_mtch" is the\n' ...
                 '  same contrast computed within distance level and then\n' ...
                 '  averaged, so it is not confounded with distance. nCell is\n' ...
                 '  how many subject x distance cells survived minCell = %d.\n'], ...
                 opt.minCell);
        fprintf(['  Only the left and right values are independent; the\n' ...
                 '  bilateral one is their average.\n']);
    end
end

%% ── Linear model: beta ~ grid distance + update type ─────────────────────
% Methods: a linear model on the LS-S beta of every update trial with one
% regressor for update type (within row = 1 / between rows = 0) and one for
% the grid (Manhattan) distance of the two swapped items. Fitted two ways,
% as for the slope above: per participant by OLS, with each coefficient
% tested against zero across participants (t-test and Wilcoxon), and as a
% mixed model over all trials with a random intercept per participant.
% Participants without both row types, or with fewer than minTrials trials,
% cannot contribute a per-participant fit and are skipped for that ROI.
modRes = {};
fprintf('\n--- Linear model: beta ~ distance + same_row ---\n');
for r = 1:numel(roiList)
    S = D(strcmp(D.roi, roiList{r}) & ~isnan(D.same_row) & ...
          ~isnan(D.distance) & ~isnan(D.beta), :);
    if height(S) < 3
        fprintf('%-18s  no trials with both distance and row type\n', roiList{r});
        continue;
    end
    subs = unique(S.participant, 'stable');
    Bq = nan(numel(subs), 2);           % per participant: [distance, same_row]
    for q = 1:numel(subs)
        m  = strcmp(S.participant, subs{q});
        x1 = S.distance(m); x2 = S.same_row(m); y = S.beta(m);
        if numel(y) < opt.minTrials || std(x1) == 0 || numel(unique(x2)) < 2; continue; end
        X = [ones(numel(y),1), x1, x2];
        if rank(X) < 3; continue; end
        b = X \ y;
        Bq(q,:) = b(2:3)';
    end
    bL = [NaN NaN]; pL = [NaN NaN];
    try
        S3 = S;
        S3.participant = categorical(S3.participant);
        lmeC = fitlme(S3, 'beta ~ distance + same_row + (1 | participant)');
        cn = lmeC.CoefficientNames;
        terms = {'distance','same_row'};
        for j = 1:2
            ij = find(strcmp(cn, terms{j}), 1);
            if ~isempty(ij)
                bL(j) = lmeC.Coefficients.Estimate(ij);
                pL(j) = lmeC.Coefficients.pValue(ij);
            end
        end
    catch ME
        warning('%s: combined LME failed (%s).', roiList{r}, ME.message);
    end
    terms = {'distance','same_row'};
    for j = 1:2
        v = Bq(~isnan(Bq(:,j)), j);
        mv = NaN; se = NaN; tv = NaN; pv = NaN; pW = NaN;
        if numel(v) >= 3 && std(v) > 0
            mv = mean(v); se = std(v)/sqrt(numel(v));
            tv = mv/se;
            pv = 2*(1 - tcdf_local(abs(tv), numel(v)-1));
            pW = wilcoxon_signed(v);
        end
        fprintf('%-18s %-9s n=%2d  mean coef %+.4f  t=%6.2f  p=%.4f  p_LME=%.4f\n', ...
            roiList{r}, terms{j}, numel(v), mv, tv, pv, pL(j));
        modRes(end+1,:) = {roiList{r}, terms{j}, numel(v), height(S), mv, se, ...
            tv, numel(v)-1, pv, pW, bL(j), pL(j)}; %#ok<AGROW>
    end
end

T = cell2table(res, 'VariableNames', ...
    {'ROI','n_subjects','n_trials','mean_slope','sem_slope','t','df', ...
     'p_unc','p_wilcoxon','mean_r','t_r','p_r','beta_LME','p_LME'});

xls = fullfile(outputDir, sprintf('tail_distance_modulation%s.xlsx', tag));
if exist(xls,'file'); delete(xls); end
writetable(T, xls, 'Sheet','Slopes');
writetable(D, xls, 'Sheet','Trials');
if ~isempty(modRes)
    writetable(cell2table(modRes, 'VariableNames', ...
        {'ROI','term','n_subjects','n_trials','mean_coef','sem_coef','t','df', ...
         'p_unc','p_wilcoxon','beta_LME','p_LME'}), xls, 'Sheet','DistanceRowModel');
end
if exist('rowRes','var') && ~isempty(rowRes)
    writetable(cell2table(rowRes, 'VariableNames', ...
        {'ROI','n_subjects','mean_within','mean_between','diff_raw','t_raw', ...
         'df','p_raw','p_wilcoxon_raw','diff_matched','t_matched', ...
         'p_matched','p_wilcoxon_matched', ...
         'n_subj_matched','n_cells_used','minCell'}), ...
        xls, 'Sheet','RowType');
end
writecell({ ...
 'Script',      [mfilename('fullpath') '.m']; ...
 'Run date',    char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')); ...
 'Distance',    'Grid_Distance from swap_pairs.csv (2x5 grid Manhattan)'; ...
 'Trials',      'correct UPDATE (swap) trials'; ...
 'Slope test',  'per-subject OLS slope, one-sample t against zero'; ...
 'Wilcoxon',    'signed-rank on the same per-subject values, NaN below 5 non-zero values'; ...
 'Correlation', 'per-subject Pearson r, Fisher z, one-sample t against zero'; ...
 'LME',         sprintf('beta ~ distance + %s, within-subject centred', ...
                ternary(strcmpi(opt.ranef,'slope'), ...
                        '(1 + distance | participant)', '(1 | participant)')); ...
 'Model',       'DistanceRowModel sheet: beta ~ distance + same_row; per-participant OLS and LME (1 | participant)'; ...
 'Excluded',    ternary(isempty(excl), 'none', strjoin(excl, ', ')); ...
 'Caveat',      'Grid_Distance==0 rows dropped as retries'; ...
 }, xls, 'Sheet','Metadata');

fprintf('\nWritten: %s\n', xls);
fprintf('Figures in %s\n', outputDir);
end


%% =========================================================================
function D = add_bilateral(D, rois, newName)
if numel(rois) < 2; return; end
subs = unique(D.participant, 'stable');
add = {};
for q = 1:numel(subs)
    A = D(strcmp(D.participant, subs{q}) & strcmp(D.roi, rois{1}), :);
    B = D(strcmp(D.participant, subs{q}) & strcmp(D.roi, rois{2}), :);
    if isempty(A) && isempty(B); continue; end
    % Rows are built to match D's columns exactly, so adding a trial-level
    % variable upstream cannot silently break the concatenation.
    n = min(height(A), height(B));
    if n == 0
        C = [A; B];
        for k = 1:height(C)
            add(end+1,:) = {subs{q}, newName, C.beta(k), ...
                C.distance(k), C.same_row(k)}; %#ok<AGROW>
        end
    else
        for k = 1:n
            add(end+1,:) = {subs{q}, newName, ...
                mean([A.beta(k), B.beta(k)]), A.distance(k), ...
                A.same_row(k)}; %#ok<AGROW>
        end
    end
end
if ~isempty(add)
    assert(size(add,2) == width(D), ...
        ['add_bilateral builds %d fields but the trial table has %d columns ' ...
         '(%s). Update this function when a trial-level variable is added.'], ...
        size(add,2), width(D), strjoin(D.Properties.VariableNames, ', '));
    D = [D; cell2table(add, 'VariableNames', D.Properties.VariableNames)];
end
end

%% =========================================================================
function plot_roi(S, slopes, subs, roiName, outputDir, tag)
% Two separate figures per ROI, one file each, no titles:
%   <ROI>_cloud<tag>   trial cloud with the group trajectory and its 95% CI
%   <ROI>_slopes<tag>  per-subject slopes, density and mean with 95% CI
%
% Both show the same quantity two ways. The cloud shows the data the slope is
% estimated from; the slope figure shows the estimate that is actually tested,
% one value per subject, which is the unit of the group statistic.
col = [0.20 0.45 0.75];

Sc = S;
for q = 1:numel(subs)
    m = strcmp(Sc.participant, subs{q});
    if ~any(m); continue; end
    Sc.beta(m)     = Sc.beta(m)     - mean(Sc.beta(m));
    Sc.distance(m) = Sc.distance(m) - mean(Sc.distance(m));
end
v    = slopes(~isnan(slopes));
nS   = numel(v);
if nS < 3; return; end
sem  = std(v)/sqrt(nS);
tc   = tcrit_local(nS-1);
safe = regexprep(roiName,'[^a-zA-Z0-9_]','_');

%% ── Figure 1: trial cloud with the group trajectory ──────────────────────
fig = figure('Visible','off','Units','centimeters','Position',[2 2 8.5 7]);
% Wider margins than the default so the offset labels below are not clipped.
ax  = axes(fig,'Units','normalized','Position',[0.21 0.21 0.75 0.75]);
hold(ax,'on');

xr = [min(Sc.distance) max(Sc.distance)];
xx = linspace(xr(1), xr(2), 60);
fill(ax, [xx fliplr(xx)], ...
    [(mean(v)+tc*sem)*xx, fliplr((mean(v)-tc*sem)*xx)], ...
    col, 'FaceAlpha',0.16, 'EdgeColor','none');

% Sizes are in points^2: 10 is a ~3.6 pt dot.
scatter(ax, Sc.distance, Sc.beta, 10, col, 'filled', ...
    'MarkerFaceAlpha', 0.22, 'MarkerEdgeColor','none');

% Group trajectory only. Per-subject regression lines are deliberately not
% drawn: with ~28 subjects they crowd the panel, and the spread they would
% show is already carried by the CI band and by the slope figure.
plot(ax, xr, mean(v)*xr, '-', 'Color',[0.10 0.10 0.10], 'LineWidth', 1.8);

style_roi_axes(ax);
xlim(ax, xr + [-0.05 0.05]*range(xr));
xlabel(ax,'Distance (centred)','FontSize',8);
ylabel(ax,'Beta (centred)','FontSize',8);
offset_labels(ax, -0.17, -0.14);

base = fullfile(outputDir, sprintf('%s_cloud%s', safe, tag));
exportgraphics(fig, [base '.png'], 'Resolution', 1200, 'BackgroundColor','white');
% Marker transparency is not supported by MATLAB's vector PDF export, so the
% cloud would be dropped; written as a high-resolution image instead.
exportgraphics(fig, [base '.pdf'], 'ContentType','image', ...
    'Resolution', 1200, 'BackgroundColor','white');
close(fig);

%% ── Figure 2: per-subject slopes ─────────────────────────────────────────
fig = figure('Visible','off','Units','centimeters','Position',[2 2 6 7]);
ax  = axes(fig,'Units','normalized','Position',[0.36 0.21 0.60 0.75]);
hold(ax,'on');
yline(ax, 0, '--', 'Color',[0.55 0.55 0.55], 'LineWidth',0.7);

XC = 1;
if nS >= 5 && exist('ksdensity','file') == 2
    [fD, yi] = ksdensity(v);
    fD = 0.26 * fD / max(fD);
    fill(ax, XC - 0.10 - [fD, zeros(1,numel(fD))], [yi, fliplr(yi)], ...
        col, 'FaceAlpha',0.20, 'EdgeColor','none');
end

scatter(ax, XC + 0.10 + beeswarm_x(v, 0.075), v, 9, col, 'filled', ...
    'MarkerFaceAlpha',0.75, 'MarkerEdgeColor','none');
errorbar(ax, XC, mean(v), tc*sem, 'o', ...
    'Color',[0.10 0.10 0.10], 'LineWidth',1.0, ...
    'MarkerFaceColor',[0.10 0.10 0.10], 'MarkerEdgeColor','none', ...
    'MarkerSize',3, 'CapSize',5);

style_roi_axes(ax);
set(ax,'XTick',[],'XColor','none');
xlim(ax,[XC-0.55 XC+0.42]);
ylabel(ax,'Slope (beta per unit distance)','FontSize',8);
offset_labels(ax, -0.20, []);

base = fullfile(outputDir, sprintf('%s_slopes%s', safe, tag));
exportgraphics(fig, [base '.png'], 'Resolution', 1200, 'BackgroundColor','white');
exportgraphics(fig, [base '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
close(fig);
end

%% =========================================================================
function style_roi_axes(ax)
set(ax,'FontSize',8,'TickDir','out','Box','off','Layer','top', ...
    'XColor',[0.25 0.25 0.25],'YColor',[0.25 0.25 0.25],'LineWidth',0.6);
end

%% =========================================================================
function offset_labels(ax, yx, xy)
% Push the axis labels away from their axis. Positions are in normalized
% axes units, so they do not drift when the figure is resized. Pass [] to
% leave that label alone. More negative = further out.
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
% Deterministic symmetric spread: points at similar values fan out sideways
% instead of being randomly jittered, so the figure is reproducible and
% overlapping subjects stay visible.
v  = v(:); n = numel(v);
xo = zeros(n,1);
if n < 2; return; end
nb = max(1, min(n, round(sqrt(n)*1.8)));
ed = linspace(min(v), max(v), nb+1); ed(end) = ed(end) + eps(ed(end));
[~,~,bin] = histcounts(v, ed);
bin(bin == 0) = 1;
for b = unique(bin)'
    ix = find(bin == b); k = numel(ix);
    if k == 1; continue; end
    [~, o] = sort(v(ix));
    xo(ix(o)) = linspace(-1, 1, k) * halfWidth * min(1, k/4);
end
end

%% =========================================================================
function tc = tcrit_local(df)
% Two-sided 95% critical t. Falls back to the normal value without Stats.
if exist('tinv','file') == 2; tc = tinv(0.975, df); else; tc = 1.96; end
end

%% =========================================================================
function influence_report(d, subs, label)
% How much does the group effect depend on any single subject?
%
% Three views, because they fail differently:
%   robust z      - flags subjects far from the median in MAD units, which a
%                   mean/SD screen would not, since the outlier inflates the SD
%                   it is being judged against
%   leave-one-out - the range of p across all n refits. If the largest p
%                   crosses the threshold, the result depends on one subject
%   Wilcoxon      - signed-rank, so an extreme value counts only by its rank
d = d(:); n = numel(d);
if n < 4; return; end

med = median(d);
mad = 1.4826 * median(abs(d - med));
z   = zeros(n,1);
if mad > 0; z = (d - med) / mad; end

pAll = 2*(1 - tcdf_local(abs(mean(d)/(std(d)/sqrt(n))), n-1));
pLOO = nan(n,1); eLOO = nan(n,1);
for k = 1:n
    v = d([1:k-1, k+1:n]);
    if std(v) == 0; continue; end
    eLOO(k) = mean(v);
    pLOO(k) = 2*(1 - tcdf_local(abs(mean(v)/(std(v)/sqrt(numel(v)))), numel(v)-1));
end
[~, iMax] = max(pLOO);          % the subject whose removal weakens it most
[~, iAbs] = max(abs(z));

w = wilcoxon_signed(d);

fprintf('    %-22s p=%.4f | LOO p %.4f-%.4f | effect %+.3f (LOO %+.3f to %+.3f)\n', ...
    label, pAll, min(pLOO), max(pLOO), mean(d), min(eLOO), max(eLOO));
fprintf('      most influential: %s (value %+.3f, robust z %+.2f) -> p=%.4f without\n', ...
    subs{iMax}, d(iMax), z(iMax), pLOO(iMax));
if abs(z(iAbs)) > 3.5 && iAbs ~= iMax
    fprintf('      largest outlier : %s (value %+.3f, robust z %+.2f)\n', ...
        subs{iAbs}, d(iAbs), z(iAbs));
end
fprintf('      Wilcoxon signed-rank p=%.4f\n', w);
if pAll < 0.05 && max(pLOO) >= 0.05
    fprintf(['      NOTE: dropping one subject takes p above 0.05 - the ' ...
             'result is not robust.\n']);
end
end

%% =========================================================================
function p = wilcoxon_signed(x)
% Two-sided Wilcoxon signed-rank against zero.
%
% Uses signrank when the Statistics Toolbox is on the path, because it gives
% the exact permutation p for small n rather than a normal approximation, and
% handles ties in the variance. The fallback below is a normal approximation
% with a continuity correction, used only if signrank is unavailable; without
% the correction it is mildly anti-conservative at these sample sizes.
x = x(~isnan(x) & x ~= 0); n = numel(x);
if n < 5; p = NaN; return; end
if exist('signrank','file') == 2
    try
        p = signrank(x);
        return;
    catch
        % fall through to the approximation
    end
end
[~, ord] = sort(abs(x));
r = nan(size(x)); r(ord) = 1:n;
% average ranks within ties
ax = abs(x); axs = ax(ord); i = 1;
while i <= n
    j = i;
    while j < n && axs(j+1) == axs(i); j = j + 1; end
    if j > i; r(ord(i:j)) = mean(i:j); end
    i = j + 1;
end
Wp = sum(r(x > 0));
mu = n*(n+1)/4;
sd = sqrt(n*(n+1)*(2*n+1)/24);
if sd == 0; p = NaN; return; end
z = (abs(Wp - mu) - 0.5) / sd;     % continuity correction
if z < 0; z = 0; end
p = erfc(z/sqrt(2));
end

%% =========================================================================
function plot_rowtype(S, mW, mB, roiName, outputDir, tag)
% Per-subject mean beta for within-row and between-row swaps, subjects joined.
cols = [0.20 0.45 0.75; 0.85 0.45 0.20];
XPOS = [1 1.6];
n = numel(mW);
if n < 3; return; end
fig = figure('Visible','off','Units','centimeters','Position',[2 2 9 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.15 0.68 0.62]);
hold(ax,'on');
yline(ax, 0, 'k--', 'LineWidth', 0.8);
for q = 1:n
    plot(ax, XPOS, [mW(q) mB(q)], '-', 'Color',[0.7 0.7 0.7 0.4], 'LineWidth',0.4);
end
Z = [mW(:), mB(:)];
for c = 1:2
    scatter(ax, repmat(XPOS(c), n, 1), Z(:,c), 14, cols(c,:), 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor','none');
end
errorbar(ax, XPOS + [-0.13 0.13], mean(Z,1), std(Z,0,1)./sqrt(n), 'ko', ...
    'LineWidth',1.0,'MarkerFaceColor','k','MarkerSize',2.5, ...
    'CapSize',4,'LineStyle','none');
set(ax,'XTick',XPOS,'XTickLabel',{'within row','between rows'}, ...
    'FontSize',9,'TickDir','out','Box','off');
xlim(ax,[XPOS(1)-0.45 XPOS(2)+0.45]);
ylabel(ax,'Mean beta (a.u.)','FontSize',8);
ax.YLabel.Units='normalized'; ax.YLabel.Position=[-0.22 0.5 0];
hold(ax,'off');
safe = regexprep(roiName,'[^a-zA-Z0-9_]','_');
exportgraphics(fig, fullfile(outputDir, sprintf('%s_rowtype%s.png', safe, tag)), ...
    'Resolution', 1200, 'BackgroundColor','white');
close(fig);
end

%% =========================================================================
function [series, ti] = load_fb_series(parentDir, subLabel, betaFiles)
series = struct('name',{},'beta',{}); ti = [];
for f = 1:numel(betaFiles)
    bf = fullfile(parentDir, subLabel, betaFiles{f});
    if ~exist(bf,'file'); continue; end
    M = load(bf);
    if isfield(M,'result') && isfield(M.result,'betaFB')
        R = M.result;
        if isempty(ti); ti = R.trialInfo; end
        for r = 1:numel(R.roiNames)
            series(end+1) = struct('name',R.roiNames{r},'beta',R.betaFB(r,:)); %#ok<AGROW>
        end
    elseif isfield(M,'roi_betas')
        rb = M.roi_betas;
        if isempty(ti); ti = rb.trialInfo; end
        flds = rb.field_names(:)';
        for r = 1:numel(flds)
            if ~isfield(rb, flds{r}); continue; end
            if ~isfield(rb.(flds{r}), 'feedback'); continue; end
            series(end+1) = struct('name',flds{r}, ...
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
function p = tcdf_local(t, df)
if exist('tcdf','file') == 2; p = tcdf(t, df); return; end
x = df / (df + t^2);
p = 1 - 0.5*betainc(x, df/2, 0.5);
if t < 0; p = 1 - p; end
end

%% =========================================================================
function o = ternary(c,a,b)
if c; o = a; else; o = b; end
end

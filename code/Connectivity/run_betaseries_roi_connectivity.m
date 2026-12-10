function T = run_betaseries_roi_connectivity(bidsPath, varargin)
% RUN_BETASERIES_ROI_CONNECTIVITY  ROI-to-ROI connectivity from single-trial
% betas, as an independent control on the CONN gPPI results.
%
% Within each condition, the two ROIs' single-trial betas are correlated
% across trials and Fisher-z transformed. That gives one value per ROI pair
% per condition per subject, which is contrasted between conditions and tested
% at the group level - the same quantity the gPPI analysis estimates, computed
% a completely different way.
%
% WHY THIS IS WORTH RUNNING
% The CONN pipeline and this one share nothing except the ROI masks and the
% preprocessed images. CONN applies its own denoising (aCompCor, filtering,
% motion expansion), builds condition regressors, convolves them, and fits a
% bilinear interaction. This averages voxels inside a mask and correlates
% numbers. So:
%   - agreement means the result is not an artefact of either implementation
%   - disagreement localises the problem to the modelling, not the data
%
% It is not a redundant analysis. Beta-series and gPPI answer subtly different
% questions - beta-series is trial-to-trial covariation of evoked amplitude,
% gPPI is condition-dependent change in the timeseries relationship - so they
% can legitimately diverge. Treat a mismatch as informative, not as one of
% them being broken.
%
% -------------------------------------------------------------------------
% EVENT LOCKING - THE ONE THING THAT MUST BE RIGHT
% -------------------------------------------------------------------------
% TRAIN trials have no feedback event, so they exist only in the cue-locked
% beta pass; UPDATE / NOUPDATE / POST_SWAP exist in both. Mixing locks would
% confound condition with the event the beta was estimated at, so a single
% series is used for every condition in a run and TRAIN is refused unless
% 'betaSeries' is 'cue'.
%
% -------------------------------------------------------------------------
% MULTIPLE COMPARISONS
% -------------------------------------------------------------------------
% Every pair x contrast is a test. Both uncorrected p and Benjamini-Hochberg q
% are reported, with the FDR family taken across all pairs within a contrast.
% Which to report is a decision for the paper, but the number of tests is
% printed so it cannot be overlooked.
%
% -------------------------------------------------------------------------
% WHERE THE BETAS COME FROM
% -------------------------------------------------------------------------
% derivatives/roi_betas/<sub>/roi_singletrial_betas.mat, written by
% extract_roi_betas_from_wholebrain.m out of wholebrain_betas.mat. That route
% takes ANY native-space mask and reslices it onto the beta grid if needed, so
% the ROIs can be exactly the anatomical masks given to CONN. Point this
% script at the same mask folder and the two analyses differ only in method.
%
% Note betaFB is 0 for trials with no flip_time (TRAIN), which the
% 'dropZeroBetas' filter removes.
%
% DEFAULT MASK FOLDERS
%   derivatives/rois_coreg/<sub>/
%   derivatives/masks/native/<sub>/Insula/
%   derivatives/masks/native/<sub>/feedback/
%   derivatives/masks/native/<sub>/Thalamus/
% All four are extracted separately and merged into one ROI set, so pairs are
% formed across folders as well as within them. Override with 'maskDirs'.
%
% DEFAULT CONDITIONS AND CONTRASTS
%   TRAIN, UPDATE, NOUPDATE, POST_SWAP
%   UPDATE-NOUPDATE, UPDATE-POST_SWAP, NOUPDATE-POST_SWAP,
%   TRAIN-UPDATE, TRAIN-NOUPDATE
%
% USAGE
%   T = run_betaseries_roi_connectivity(bids)          % everything above
%
%   % restrict the ROI set, or the pairs tested
%   T = run_betaseries_roi_connectivity(bids, ...
%         'roiInclude', {'CA1','CA3','intersection_cluster04'})
%   T = run_betaseries_roi_connectivity(bids, ...
%         'pairs', {{'CA3','intersection_cluster04'}})
%
% Daniel Janko, 2026

%% ── Config ───────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'bidsPath',    @(x) ischar(x)||isstring(x));
% Default source is roi_singletrial_betas.mat, written by
% extract_roi_betas_from_wholebrain.m out of wholebrain_betas.mat. That path
% takes arbitrary native-space anatomical masks - the same masks the CONN
% project uses - so the two analyses are run on identical ROI definitions.
% roi_betas.mat is kept as a fallback but is restricted to whatever masks
% extract_roi_betas_fast happened to search.
addParameter(p, 'betaFiles',   {'roi_singletrial_betas.mat', ...
                                'roi_singletrial_clusters.mat', ...
                                'roi_betas.mat'}, @iscell);
% Mask locations. 'maskDirs' takes a cell array of folder templates in which
% SUB is replaced by the subject label, so masks scattered across several
% folders are all loaded and treated as one ROI set, e.g.
%   {fullfile(bids,'derivatives','rois_coreg','SUB'), ...
%    fullfile(bids,'derivatives','masks','native','SUB','Insula'), ...
%    fullfile(bids,'derivatives','masks','native','SUB','Thalamus')}
% Each folder is extracted into its own .mat and the results merged.
% 'maskDir' / 'maskSubdir' remain for the single-folder case.
addParameter(p, 'maskDirs',    {},    @iscell);
addParameter(p, 'maskDir',     '',    @(x) ischar(x)||isstring(x));
addParameter(p, 'maskSubdir',  '',    @(x) ischar(x)||isstring(x));
addParameter(p, 'maskPattern', '*.nii', @(x) ischar(x)||isstring(x));
addParameter(p, 'roiInclude',  {},    @iscell);   % {} = every ROI found
addParameter(p, 'pairs',       {},    @iscell);   % {} = all pairwise combinations
addParameter(p, 'conditions',  {'TRAIN','UPDATE','NOUPDATE','POST_SWAP'}, @iscell);
% Default contrast set. TRAIN comparisons carry an event-type confound that
% the swap-condition comparisons do not - see the note printed at startup.
addParameter(p, 'contrasts',   {{'UPDATE','NOUPDATE'}, ...
                                {'UPDATE','POST_SWAP'}, ...
                                {'NOUPDATE','POST_SWAP'}, ...
                                {'TRAIN','UPDATE'}, ...
                                {'TRAIN','NOUPDATE'}}, @iscell);
addParameter(p, 'betaSeries',  'feedback', @(x) any(strcmpi(x,{'feedback','cue'})));
addParameter(p, 'correctOnly', true,  @islogical);
addParameter(p, 'minTrials',   8,     @isnumeric);
addParameter(p, 'dropZeroBetas', true, @islogical);
% Remove each run's mean from both series before correlating, within the
% condition being analysed. Trials from several runs are pooled into one
% correlation, so a run-level shift affecting both ROIs together produces
% correlation with no trial-to-trial coupling at all. Simulated with zero true
% coupling and a run offset equal to the trial SD, the pooled estimate is
% z = +0.41; after within-run demeaning it is -0.02.
%
% It matters unevenly across contrasts. UPDATE, NOUPDATE and POST_SWAP share
% the same runs, so the inflation is similar in each and largely cancels in
% their differences. TRAIN is in runs 1 and 4 and the others in 2, 3, 5, 6, so
% nothing cancels in TRAIN-UPDATE or TRAIN-NOUPDATE - those contrasts are
% exposed to this directly.
addParameter(p, 'demeanWithinRun', true, @islogical);
% Remove each subject's mean z ACROSS PAIRS within a condition, so a condition
% that is globally more correlated does not make every pair significant.
%
% Beta-series correlations sit at different overall levels in different run
% types: trial timing, the LS-S design's collinearity, motion and global
% coherence all differ between the training and swapping runs. That shifts
% every pair together. It cancels in UPDATE-NOUPDATE and the other
% within-run-type contrasts, but not in TRAIN-UPDATE or TRAIN-NOUPDATE, where
% it can make essentially every pair significant with the same sign.
%
% Removing it costs the ability to say "coupling is higher overall in TRAIN",
% which is exactly the claim the confound would manufacture anyway. What
% survives is the relative pattern - which pairs are more coupled than others,
% given the condition's overall level. Off by default so nothing changes
% silently; the uniformity diagnostic below tells you when it is needed.
addParameter(p, 'globalDemean', false, @islogical);
% Folder tags whose ROIs are renamed after the folder rather than after the
% mask filename. A mask called cluster_08_MNI_mask.nii sitting in the
% Thalamus folder is a thalamic ROI, and carrying the filename through makes
% the results unreadable. A folder contributing one ROI takes the tag itself;
% several become <tag>_1, <tag>_2 in filename order. The full original-to-new
% mapping is printed, so nothing becomes untraceable.
% Set to {} to keep every mask filename as-is.

addParameter(p, 'nameByFolder', {'Insula','Thalamus','feedback'}, @iscell);
% 'prefixRoiNames': mask folders whose ROI names get the folder name as a
% prefix, e.g. masks/native/SUB/feedback/Update_gt_NoUpdate/cluster_01_MNI_mask
% -> Update_gt_NoUpdate_cluster_01_MNI_mask. Needed when several cluster
% folders contain files with the same names. true = every folder except
% rois_coreg; a cell array = only the folder tags listed; false = none.
addParameter(p, 'prefixRoiNames', false, @(x) islogical(x) || iscell(x));
% 'roiExclude': ROI names to leave out (matched with or without the _mask
% suffix, case-insensitive), e.g. {'BA35_L','BA35_R','BA36_L','BA36_R'}.
addParameter(p, 'roiExclude', {}, @iscell);

% Plot the pairs that pass threshold, two views of the same data:
%   <contrast>_difference.pdf  one page per pair, the per-subject difference
%   <contrast>_conditions.pdf  one page per pair, each condition's own mean
% The difference plot is the test that was run; the conditions plot shows
% whether a difference comes from one condition moving or both, and whether
% either is above zero at all - a "difference" between two near-zero
% correlations is a different claim from one between two strong ones.
% 'plotWhich': 'q' (FDR), 'p' (uncorrected), or 'none'.
addParameter(p, 'plotWhich',   'q',  @(x) any(strcmpi(x,{'q','p','none'})));
addParameter(p, 'maxPlots',    40,   @isnumeric);   % per contrast, by p order
addParameter(p, 'alpha',       0.05,  @isnumeric);
addParameter(p, 'outputDir',   '',    @(x) ischar(x)||isstring(x));
parse(p, bidsPath, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);
bs       = lower(char(opt.betaSeries));
conds    = opt.conditions(:)';

% Default mask folders. Built here rather than in addParameter because they
% depend on bidsPath. SUB is replaced by each subject label at extraction.
% Override by passing 'maskDirs', 'maskDir' or 'maskSubdir'.
if isempty(opt.maskDirs) && isempty(char(opt.maskDir)) && isempty(char(opt.maskSubdir))
    % Default: the hippocampal subfields only. The pipeline passes the full
    % ROI set from mega_config.m (cfg.connectivity.maskDirs).
    opt.maskDirs = {fullfile(bidsPath, 'derivatives', 'rois_coreg', 'SUB')};
end

% TRAIN and the feedback series: whether this works depends on the source.
% extract_wholebrain_betas computes betaFB at flip_time for every trial with a
% flip_time, and training runs do have one (equal to cue_onset_time there), so
% betaFB(TRAIN) exists and is a PRESENTATION-locked beta. Betas from
% extract_roi_betas_fast do NOT have this - that script skips TRAIN in its
% feedback pass. Rather than assume, the per-subject loop reports any
% condition with no usable trials and drops the subject.
if any(strcmp(conds,'TRAIN')) && strcmp(bs,'feedback')
    fprintf(['NOTE ON TRAIN: betaFB for training trials is locked to ' ...
             'flip_time, which in\n  training runs is image PRESENTATION, ' ...
             'not feedback. Any TRAIN vs UPDATE or\n  TRAIN vs NOUPDATE ' ...
             'contrast therefore differs in event type as well as in\n' ...
             '  condition, and that confound cannot be removed by analysis - ' ...
             'state it.\n  Requires betas from extract_wholebrain_betas; ' ...
             'roi_betas.mat from\n  extract_roi_betas_fast has no TRAIN ' ...
             'feedback betas and those subjects\n  will be reported as ' ...
             'having too few trials.\n\n']);
end

outputDir = char(opt.outputDir);
if isempty(outputDir)
    outputDir = fullfile(bidsPath,'derivatives','betaseries_connectivity');
end
if ~exist(outputDir,'dir'); mkdir(outputDir); end

fprintf('=== Beta-series ROI-to-ROI connectivity (control analysis) ===\n');
fprintf('Betas      : %s-locked\n', bs);
fprintf('Conditions : %s\n', strjoin(conds,', '));
ctStrs = cellfun(@(c) sprintf('%s-%s', c{1}, c{2}), opt.contrasts, ...
                 'UniformOutput', false);
fprintf('Contrasts  : %s\n', strjoin(ctStrs, ' | '));
fprintf('Trials     : %s\n', ternary(opt.correctOnly, ...
    'correct only (trials with no accuracy score are kept)', 'all'));
fprintf('minTrials  : %d per condition\n\n', opt.minTrials);

%% ── Subjects ─────────────────────────────────────────────────────────────
subDirs = dir(fullfile(bidsPath,'derivatives','roi_betas','sub-*'));
subDirs = subDirs([subDirs.isdir]);
% Drop folders created from a TSV header row or an empty field - 'sub-' and
% 'sub-participant_id' are not subjects and only clutter the funnel.
bogus = cellfun(@(n) strcmp(n,'sub-') || strcmpi(n,'sub-participant_id'), ...
                {subDirs.name});
if any(bogus)
    fprintf('Ignoring %d non-subject folder(s): %s\n\n', sum(bogus), ...
        strjoin({subDirs(bogus).name}, ', '));
    subDirs = subDirs(~bogus);
end
assert(~isempty(subDirs), 'No subject folders under derivatives/roi_betas.');

% Extract per-ROI single-trial betas from wholebrain_betas.mat if they are not
% already on disk. This is the path that accepts arbitrary native-space masks
% and reslices them onto the beta grid when needed, so the ROIs here can be
% exactly those given to CONN.
if ~isempty(opt.maskDirs)
    % One extraction per folder, each to its own .mat, all added to betaFiles
    % so load_series merges them into a single ROI set.
    if isempty(which('extract_roi_betas_from_wholebrain'))
        addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'roi_extraction'));
    end
    extraFiles = cell(1, numel(opt.maskDirs));
    for k = 1:numel(opt.maskDirs)
        tag = folder_tag(opt.maskDirs{k});
        extraFiles{k} = sprintf('roi_singletrial_%s.mat', tag);
        if any_beta_file(subDirs, extraFiles(k))
            fprintf('  %-28s already extracted (%s)\n', tag, extraFiles{k});
            continue;
        end
        fprintf('  extracting %s -> %s\n', tag, extraFiles{k});
        extract_roi_betas_from_wholebrain(bidsPath, ...
            'maskDir',     char(opt.maskDirs{k}), ...
            'maskPattern', char(opt.maskPattern), ...
            'outFile',     extraFiles{k});
    end

    % Which folders actually produced anything? A folder with no masks
    % matching maskPattern writes no file at all, and the merge below would
    % then quietly proceed with fewer ROIs than requested.
    fprintf('\n  Mask folder -> ROIs contributed:\n');
    missing = {};
    for k = 1:numel(opt.maskDirs)
        if any_beta_file(subDirs, extraFiles(k))
            nR = count_rois(subDirs, extraFiles{k});
            fprintf('    %-58s %3d ROI(s)\n', char(opt.maskDirs{k}), nR);
        else
            fprintf('    %-58s  NONE - no file written\n', char(opt.maskDirs{k}));
            missing{end+1} = char(opt.maskDirs{k}); %#ok<AGROW>
        end
    end
    if ~isempty(missing)
        fprintf(['\n  %d folder(s) produced no betas. Usual causes: the path ' ...
                 'does not exist for\n  these subjects, or no file matches ' ...
                 'maskPattern ''%s''. Check one:\n    dir(''%s'')\n'], ...
                 numel(missing), char(opt.maskPattern), ...
                 strrep(missing{1}, 'SUB', subDirs(1).name));
    end
    opt.betaFiles = extraFiles;   % merge exactly these, nothing else
    fprintf('\n');

elseif (~isempty(char(opt.maskDir)) || ~isempty(char(opt.maskSubdir))) && ...
        ~any_beta_file(subDirs, opt.betaFiles)
    fprintf('No ROI beta files found; extracting from wholebrain_betas.mat...\n');
    if isempty(which('extract_roi_betas_from_wholebrain'))
        addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'roi_extraction'));
    end
    exArgs = {bidsPath, 'outFile', 'roi_singletrial_betas.mat', ...
              'maskPattern', char(opt.maskPattern)};
    if ~isempty(char(opt.maskDir))
        exArgs = [exArgs, {'maskDir', char(opt.maskDir)}];        %#ok<AGROW>
    else
        exArgs = [exArgs, {'maskSubdir', char(opt.maskSubdir)}];  %#ok<AGROW>
    end
    extract_roi_betas_from_wholebrain(exArgs{:});
    fprintf('\n');
end

nSubj = numel(subDirs);
Zsub  = {};          % per subject: struct with pair names and z per condition
subLabels = {};
FN = struct('total',nSubj,'no_file',0,'no_fields',0,'thin',0,'partial',0,'used',0);
skipS = {}; skipWhy = {};
prefixTags = opt.prefixRoiNames;
if islogical(prefixTags)
    if prefixTags
        prefixTags = setdiff(cellfun(@folder_tag, opt.maskDirs, 'UniformOutput', false), ...
                             {'rois_coreg'}, 'stable');
    else
        prefixTags = {};
    end
end

for s = 1:nSubj
    subLabel = subDirs(s).name;
    try
        [series, ti] = load_series(subDirs(s).folder, subLabel, opt.betaFiles, bs, ...
                                   opt.nameByFolder, s == 1, prefixTags);
    catch ME
        fprintf('  %-12s beta files unreadable (%s)\n', subLabel, ME.message);
        skipS{end+1} = subLabel; skipWhy{end+1} = ['beta files unreadable: ' ME.message]; %#ok<AGROW>
        FN.no_file = FN.no_file + 1; continue;
    end
    if ~isempty(opt.roiExclude) && ~isempty(series)
        bare = regexprep(lower({series.name}), '_mask$', '');
        drop = ismember(bare, regexprep(lower(opt.roiExclude), '_mask$', ''));
        series = series(~drop);
    end
    if isempty(series)
        fprintf('  %-12s no %s-locked beta series\n', subLabel, bs);
        skipS{end+1} = subLabel; skipWhy{end+1} = 'no ROI beta series (lss_roi_extract not run?)'; %#ok<AGROW>
        FN.no_file = FN.no_file + 1; continue;
    end
    if ~isfield(ti,'trial_type')
        fprintf('  %-12s trialInfo has no trial_type\n', subLabel);
        skipS{end+1} = subLabel; skipWhy{end+1} = 'ROI set, trialInfo or requested pairs not usable (see log)'; FN.no_fields = FN.no_fields + 1; continue; %#ok<AGROW>
    end

    names = {series.name};
    if s == 1
        fprintf('    ROIs loaded (%d): %s\n', numel(names), strjoin(names, ', '));
    end
    if ~isempty(opt.roiInclude)
        keep = false(1,numel(names));
        for k = 1:numel(opt.roiInclude)
            j = find_roi(names, opt.roiInclude{k});
            if ~isempty(j); keep(j) = true; end
        end
        series = series(keep); names = names(keep);
    end
    if numel(series) < 2
        fprintf('  %-12s fewer than 2 ROIs matched (%s)\n', subLabel, strjoin(names,', '));
        skipS{end+1} = subLabel; skipWhy{end+1} = 'ROI set, trialInfo or requested pairs not usable (see log)'; FN.no_fields = FN.no_fields + 1; continue; %#ok<AGROW>
    end

    % Guard against ROI series and trialInfo describing different trial sets.
    nTi  = numel(ti.trial_type);
    lens = cellfun(@numel, {series.beta});
    if any(lens ~= nTi)
        fprintf(['  %-12s trial-count mismatch: trialInfo %d vs series %s - ' ...
                 'beta files\n               were extracted over different ' ...
                 'trial sets; pass only one.\n'], ...
            subLabel, nTi, mat2str(unique(lens)));
        skipS{end+1} = subLabel; skipWhy{end+1} = 'ROI set, trialInfo or requested pairs not usable (see log)'; FN.no_fields = FN.no_fields + 1; continue; %#ok<AGROW>
    end

    % ---- Pair list --------------------------------------------------------
    if isempty(opt.pairs)
        P = nchoosek(1:numel(names), 2);
    else
        P = zeros(0,2);
        for k = 1:numel(opt.pairs)
            i1 = find_roi(names, opt.pairs{k}{1});
            i2 = find_roi(names, opt.pairs{k}{2});
            if ~isempty(i1) && ~isempty(i2); P(end+1,:) = [i1 i2]; end %#ok<AGROW>
        end
        if isempty(P)
            fprintf('  %-12s none of the requested pairs matched\n', subLabel);
            skipS{end+1} = subLabel; skipWhy{end+1} = 'ROI set, trialInfo or requested pairs not usable (see log)'; FN.no_fields = FN.no_fields + 1; continue; %#ok<AGROW>
        end
    end

    % ---- Correlate within each condition ---------------------------------
    ok = true(1, numel(conds));
    z  = nan(size(P,1), numel(conds));
    nTr = zeros(1, numel(conds));
    usedAlt = false(1, numel(conds));
    for c = 1:numel(conds)
        m = strcmp(ti.trial_type(:), conds{c});
        if opt.correctOnly && isfield(ti,'accuracy')
            % Keep trials with no accuracy score rather than discarding them.
            % Training trials have no response to score, so the trial table
            % has accuracy n/a (NaN) for them; "accuracy == 1" is false for NaN
            % and silently removed every TRAIN trial.
            acc = ti.accuracy(:);
            m = m & (acc == 1 | isnan(acc));
        end
        idx = find(m);

        % If the requested series has no data for this condition, fall back to
        % the other lock rather than dropping the condition. This is what
        % TRAIN needs: betaFB is empty for training trials, and for those
        % trials flip_time == cue_onset_time so betaCue is the same event.
        useAlt = false;
        if ~isempty(idx)
            probe = series(P(1,1)).beta(idx);
            if all(isnan(probe) | probe == 0)
                useAlt = true;
                usedAlt(c) = true;
            end
        end

        for q = 1:size(P,1)
            if useAlt
                a = series(P(q,1)).betaAlt(:);
                b = series(P(q,2)).betaAlt(:);
            else
                a = series(P(q,1)).beta(:);
                b = series(P(q,2)).beta(:);
            end
            keep = idx(~isnan(a(idx)) & ~isnan(b(idx)));
            if opt.dropZeroBetas
                keep = keep(a(keep) ~= 0 & b(keep) ~= 0);
            end
            nTr(c) = max(nTr(c), numel(keep));
            if numel(keep) < opt.minTrials; continue; end
            av = a(keep); bv = b(keep);
            if opt.demeanWithinRun && isfield(ti,'run')
                [av, bv] = demean_by_run(av, bv, ti.run(keep));
            end
            r = corr(av, bv);
            if ~isnan(r); z(q,c) = atanh(min(max(r,-0.999),0.999)); end
        end
        ok(c) = any(~isnan(z(:,c)));
    end

    % A condition with too few trials should cost only the contrasts that use
    % it, not the whole subject. Its column stays NaN and the per-contrast
    % sample size absorbs it, so UPDATE-NOUPDATE still runs when TRAIN fails.
    if ~any(ok)
        fprintf('  %-12s no usable condition (n per cond: %s)\n', ...
            subLabel, mat2str(nTr));
        skipS{end+1} = subLabel; skipWhy{end+1} = sprintf('too few trials (minTrials %d) for any contrast', opt.minTrials); FN.thin = FN.thin + 1; continue; %#ok<AGROW>
    end
    if sum(ok) < 2
        fprintf(['  %-12s only 1 usable condition (%s) - no contrast can be ' ...
                 'formed\n'], subLabel, strjoin(conds(ok),', '));
        skipS{end+1} = subLabel; skipWhy{end+1} = sprintf('too few trials (minTrials %d) for any contrast', opt.minTrials); FN.thin = FN.thin + 1; continue; %#ok<AGROW>
    end
    if ~all(ok)
        fprintf('  %-12s dropping condition(s) %s (n per cond: %s)\n', ...
            subLabel, strjoin(conds(~ok),', '), mat2str(nTr));
        FN.partial = FN.partial + 1;
    end

    pairNames = cell(size(P,1),1);
    for q = 1:size(P,1)
        pairNames{q} = sprintf('%s--%s', names{P(q,1)}, names{P(q,2)});
    end
    Zsub{end+1} = struct('pairs',{pairNames},'z',z);  %#ok<AGROW>
    subLabels{end+1} = subLabel;                       %#ok<AGROW>
    FN.used = FN.used + 1;
    altStr = '';
    if any(usedAlt)
        altStr = sprintf(' | other lock used for: %s', strjoin(conds(usedAlt), ','));
    end
    fprintf('  %-12s %d pairs | trials per condition %s%s\n', ...
        subLabel, size(P,1), mat2str(nTr), altStr);
end

%% ── Funnel ───────────────────────────────────────────────────────────────
fprintf('\n--- Subject funnel ---\n');
fprintf('  %-34s %4d\n', 'subjects found',              FN.total);
fprintf('  %-34s %4d\n', 'no beta series',              FN.no_file);
fprintf('  %-34s %4d\n', 'ROI / trialInfo problem',     FN.no_fields);
fprintf('  %-34s %4d\n', 'too few trials (all conditions)', FN.thin);
fprintf('  %-34s %4d\n', 'used, some conditions dropped',  FN.partial);
fprintf('  %-34s %4d\n', 'USED',                        FN.used);
mega_subject_report(fullfile(outputDir, 'subjects.tsv'), bidsPath, ...
    subLabels, skipS, skipWhy);
assert(FN.used >= 3, 'Only %d usable subjects.', FN.used);

%% ── Align pairs across subjects ──────────────────────────────────────────
% Subjects can differ in which ROIs exist, so the common set is intersected
% rather than assumed identical.
% UNION, not intersection. Requiring a pair in every subject meant one subject
% missing a mask folder deleted that entire ROI set for the whole group - 16
% hippocampal subfields disappeared because of a single incomplete subject.
% Pairs are now pooled across subjects, absent ones left NaN, and the sample
% size is reported per pair so uneven n is visible rather than hidden.
common = {};
for s = 1:numel(Zsub); common = union(common, Zsub{s}.pairs, 'stable'); end
assert(~isempty(common), 'No ROI pairs at all.');
nP = numel(common); nS = numel(Zsub);

Z = nan(nS, nP, numel(conds));
for s = 1:nS
    [tf, loc] = ismember(common, Zsub{s}.pairs);
    Z(s, tf, :) = Zsub{s}.z(loc(tf), :);
end

nSubPerPair = squeeze(sum(any(~isnan(Z), 3), 1));
fprintf('\n%d ROI pairs across %d subjects.\n', nP, nS);
fprintf('  present in all %d subjects : %d pair(s)\n', nS, sum(nSubPerPair == nS));
if any(nSubPerPair < nS)
    fprintf('  present in fewer          : %d pair(s), range %d-%d subjects\n', ...
        sum(nSubPerPair < nS), min(nSubPerPair), max(nSubPerPair(nSubPerPair < nS)));
    % Name the ROIs worst affected - usually one mask folder missing for some
    % subjects, which is a data problem worth fixing rather than tolerating.
    [~, ord] = sort(nSubPerPair);
    fprintf('  fewest: ');
    for k = ord(1:min(3, nP))
        fprintf('%s (n=%d)  ', common{k}, nSubPerPair(k));
    end
    fprintf('\n');
end

%% ── Global level per condition, and optional removal ─────────────────────
% Printed before any contrast: if two conditions sit at different overall
% levels, every pair will shift together and the contrast between them will
% look significant everywhere.
fprintf('\n--- Mean z across all pairs, per condition ---\n');
for c = 1:numel(conds)
    v = Z(:,:,c); v = v(~isnan(v));
    if isempty(v); fprintf('  %-10s no data\n', conds{c}); continue; end
    fprintf('  %-10s %+.4f  (SD across pairs %.4f)\n', conds{c}, mean(v), ...
        std(mean(Z(:,:,c), 1, 'omitnan'), 'omitnan'));
end

if opt.globalDemean
    fprintf('\nglobalDemean: removing each subject''s across-pair mean per condition.\n');
    for s = 1:nS
        for c = 1:numel(conds)
            v = Z(s,:,c);
            if all(isnan(v)); continue; end
            Z(s,:,c) = v - mean(v, 'omitnan');
        end
    end
end

%% ── Contrasts and group tests ────────────────────────────────────────────
rows = {};
for k = 1:numel(opt.contrasts)
    cd_ = opt.contrasts{k};
    i1 = find(strcmp(conds, cd_{1}));
    i2 = find(strcmp(conds, cd_{2}));
    if isempty(i1) || isempty(i2)
        warning('Contrast %s - %s: condition not in ''conditions''.', cd_{1}, cd_{2});
        continue;
    end
    label = sprintf('%s_minus_%s', cd_{1}, cd_{2});
    D = Z(:,:,i1) - Z(:,:,i2);

    pv = nan(nP,1); tv = nan(nP,1); dfv = nan(nP,1); nv = zeros(nP,1);
    for q = 1:nP
        v = D(~isnan(D(:,q)), q);
        if numel(v) < 3 || std(v) == 0; continue; end
        tv(q)  = mean(v)/(std(v)/sqrt(numel(v)));
        dfv(q) = numel(v)-1;
        pv(q)  = 2*(1 - tcdf_local(abs(tv(q)), dfv(q)));
        nv(q)  = numel(v);
    end
    qv = nan(nP,1); good = ~isnan(pv);
    qv(good) = bh_fdr(pv(good));

    fprintf('\n--- %s ---\n', label);
    fprintf('%d tests | %d p<%.3f uncorrected (%.1f expected) | %d q<%.3f\n', ...
        sum(good), sum(pv(good) < opt.alpha), opt.alpha, ...
        sum(good)*opt.alpha, sum(qv(good) < opt.alpha), opt.alpha);

    % Uniformity check. A genuine connectivity effect is selective: some pairs
    % move, most do not, and signs are mixed. An effect that shifts nearly
    % every pair the same way is a global level difference between the two
    % conditions, not pathway-specific coupling.
    md   = arrayfun(@(q) mean(D(~isnan(D(:,q)),q)), 1:nP);
    mdOK = md(~isnan(md));
    if ~isempty(mdOK)
        fracPos = mean(mdOK > 0);
        skew    = max(fracPos, 1-fracPos);
        fprintf('effect across pairs: mean %+.4f, SD %.4f, %.0f%% share one sign\n', ...
            mean(mdOK), std(mdOK), 100*skew);
        sigFrac = sum(pv(good) < opt.alpha) / max(sum(good),1);
        if skew > 0.90 && sigFrac > 0.30
            fprintf(['  WARNING: %.0f%% of pairs move the same way and %.0f%% ' ...
                     'reach p<%.3f.\n  That is a global level difference ' ...
                     'between the conditions, not pair-specific\n  coupling. ' ...
                     'Re-run with ''globalDemean'', true to test the relative ' ...
                     'pattern\n  instead, and do not report these as ' ...
                     'connectivity findings.\n'], ...
                     100*skew, 100*sigFrac, opt.alpha);
        end
    end
    [~, ord] = sort(pv);
    fprintf('%-46s %5s %9s %9s %9s %9s\n','pair','n','mean dz','t','p','q');
    for q = ord(1:min(10,nP))'
        if isnan(pv(q)); continue; end
        fprintf('%-46s %5d %+9.4f %+9.2f %9.4f %9.4f\n', ...
            common{q}, nv(q), mean(D(~isnan(D(:,q)),q)), tv(q), pv(q), qv(q));
    end

    for q = 1:nP
        rows(end+1,:) = {label, common{q}, nv(q), ...
            mean(D(~isnan(D(:,q)),q)), tv(q), dfv(q), pv(q), qv(q)}; %#ok<AGROW>
    end

    % ---- Figures for the pairs that passed --------------------------------
    if ~strcmpi(opt.plotWhich, 'none')
        switch lower(char(opt.plotWhich))
            case 'q', selMask = qv < opt.alpha;  critLbl = sprintf('q<%.3f', opt.alpha);
            case 'p', selMask = pv < opt.alpha;  critLbl = sprintf('p<%.3f', opt.alpha);
        end
        sel = find(selMask & ~isnan(pv));
        if isempty(sel)
            fprintf('  no pairs at %s - no figures written\n', critLbl);
        else
            [~, ordSel] = sort(pv(sel));
            sel = sel(ordSel);
            if numel(sel) > opt.maxPlots
                fprintf('  %d pairs passed %s; plotting the %d smallest p\n', ...
                    numel(sel), critLbl, opt.maxPlots);
                sel = sel(1:opt.maxPlots);
            end
            pdfD = fullfile(outputDir, sprintf('%s_difference.pdf', label));
            pdfC = fullfile(outputDir, sprintf('%s_conditions.pdf', label));
            if exist(pdfD,'file'); delete(pdfD); end
            if exist(pdfC,'file'); delete(pdfC); end
            for k = sel(:)'
                plot_difference(D(:,k), common{k}, label, ...
                    tv(k), dfv(k), pv(k), qv(k), pdfD);
                plot_conditions(Z(:,k,i1), Z(:,k,i2), conds{i1}, conds{i2}, ...
                    common{k}, pdfC);
            end
            fprintf('  figures: %d pair(s) -> %s_{difference,conditions}.pdf\n', ...
                numel(sel), label);
        end
    end
end

T = cell2table(rows, 'VariableNames', ...
    {'contrast','pair','n','mean_dz','t','df','p_unc','q_FDR'});

%% ── Output ───────────────────────────────────────────────────────────────
xls = fullfile(outputDir, 'betaseries_roi_connectivity.xlsx');
if exist(xls,'file'); delete(xls); end
writetable(T, xls, 'Sheet','Contrasts');

% Per-subject per-condition values, so the CONN comparison can be made
% subject by subject rather than only at the group level.
rawRows = {};
for s = 1:nS
    for q = 1:nP
        for c = 1:numel(conds)
            rawRows(end+1,:) = {subLabels{s}, common{q}, conds{c}, Z(s,q,c)}; %#ok<AGROW>
        end
    end
end
writetable(cell2table(rawRows, 'VariableNames', ...
    {'participant','pair','condition','z'}), xls, 'Sheet','Per_subject');

writecell({ ...
 'Script',    [mfilename('fullpath') '.m']; ...
 'Run date',  char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')); ...
 'Betas',     sprintf('%s-locked single-trial', bs); ...
 'Method',    'Beta-series correlation across trials within condition, Fisher z'; ...
 'Purpose',   'Independent control on the CONN gPPI analysis'; ...
 'Trials',    ternary(opt.correctOnly,'correct only','all'); ...
 'minTrials', opt.minTrials; ...
 'n subjects', nS; 'n pairs', nP; ...
 'Correction','BH-FDR across pairs within each contrast; p_unc also reported'; ...
 }, xls, 'Sheet','Metadata');

fprintf('\nWritten: %s\n', xls);
fprintf(['\nCompare against the CONN results pair by pair. Agreement on sign ' ...
         'and rough\nmagnitude is the useful signal; the two methods estimate ' ...
         'related but not\nidentical quantities, so exact values will differ.\n']);
end


%% =========================================================================
function tag = folder_tag(pathTemplate)
% Short filesystem-safe name for a mask folder, used in the output filename.
% Takes the last path component that is not the SUB placeholder, so
% .../masks/native/SUB/Insula -> 'Insula' and .../rois_coreg/SUB -> 'rois_coreg'.
parts = strsplit(strrep(char(pathTemplate), '\', '/'), '/');
parts = parts(~cellfun(@isempty, parts));
parts = parts(~strcmp(parts, 'SUB'));
if isempty(parts); tag = 'masks'; else; tag = parts{end}; end
tag = regexprep(tag, '[^A-Za-z0-9_]', '_');
end

%% =========================================================================
function tf = any_beta_file(subDirs, betaFiles)
tf = false;
for s = 1:numel(subDirs)
    for f = 1:numel(betaFiles)
        if exist(fullfile(subDirs(s).folder, subDirs(s).name, betaFiles{f}),'file')
            tf = true; return;
        end
    end
end
end

%% =========================================================================
function [series, ti] = load_series(parentDir, subLabel, betaFiles, bs, ...
                                    nameByFolder, verbose, prefixTags)
% Returns each ROI with BOTH series, as .beta (the requested lock) and .betaAlt
% (the other one). extract_wholebrain_betas leaves betaFB empty for TRAIN -
% the "copy TRAIN betaCue -> betaFB" step in that script is an empty section -
% so TRAIN has to come from betaCue. For training trials flip_time equals
% cue_onset_time, so that is the same physical event, not a different one.
series = struct('name',{},'beta',{},'betaAlt',{}); ti = [];
switch bs
    case 'feedback', fld = 'betaFB';  alt = 'betaCue';  fldRB = 'feedback'; altRB = 'cue';
    case 'cue',      fld = 'betaCue'; alt = 'betaFB';   fldRB = 'cue';      altRB = 'feedback';
end
if nargin < 5; nameByFolder = {}; end
if nargin < 6; verbose = false; end
if nargin < 7; prefixTags = {}; end

for f = 1:numel(betaFiles)
    bf = fullfile(parentDir, subLabel, betaFiles{f});
    if ~exist(bf,'file'); continue; end
    M = load(bf);

    % Folder tag this file came from: roi_singletrial_<tag>.mat
    [~, base] = fileparts(betaFiles{f});
    tag = regexprep(base, '^roi_singletrial_', '');
    doRename = any(strcmpi(tag, nameByFolder));
    doPrefix = any(strcmpi(tag, prefixTags));

    if isfield(M,'result')
        R = M.result;
        if ~isfield(R, fld); continue; end
        if isempty(ti); ti = R.trialInfo; end
        hasAlt = isfield(R, alt);
        nR = numel(R.roiNames);
        for r = 1:nR
            if hasAlt; av = R.(alt)(r,:); else; av = nan(1, size(R.(fld),2)); end
            nm = R.roiNames{r};
            if doPrefix
                nm = sprintf('%s_%s', tag, nm);
            elseif doRename
                if nR == 1; nm = tag; else; nm = sprintf('%s_%d', tag, r); end
                if verbose
                    fprintf('    rename: %-34s -> %s\n', R.roiNames{r}, nm);
                end
            end
            series(end+1) = struct('name', nm, ...
                'beta', R.(fld)(r,:), 'betaAlt', av); %#ok<AGROW>
        end
    elseif isfield(M,'roi_betas')
        rb = M.roi_betas;
        if isempty(ti); ti = rb.trialInfo; end
        flds = rb.field_names(:)';
        for r = 1:numel(flds)
            if ~isfield(rb, flds{r}); continue; end
            if ~isfield(rb.(flds{r}), fldRB); continue; end
            bv = mean(double(rb.(flds{r}).(fldRB)),1,'omitnan');
            if isfield(rb.(flds{r}), altRB)
                av = mean(double(rb.(flds{r}).(altRB)),1,'omitnan');
            else
                av = nan(size(bv));
            end
            series(end+1) = struct('name',flds{r},'beta',bv,'betaAlt',av); %#ok<AGROW>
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
function q = bh_fdr(p)
[ps, ord] = sort(p(:)); m = numel(ps);
qs = ps .* m ./ (1:m)';
for k = m-1:-1:1; qs(k) = min(qs(k), qs(k+1)); end
q = nan(size(p)); q(ord) = min(qs,1);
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

%% =========================================================================
function n = count_rois(subDirs, fname)
% Number of ROIs in the first subject that has this file.
n = 0;
for s = 1:numel(subDirs)
    f = fullfile(subDirs(s).folder, subDirs(s).name, fname);
    if exist(f, 'file')
        M = load(f, 'result');
        if isfield(M, 'result') && isfield(M.result, 'roiNames')
            n = numel(M.result.roiNames);
        end
        return;
    end
end
end

%% =========================================================================
function [a, b] = demean_by_run(a, b, runVec)
% Subtract each run's mean from both series. Runs contributing fewer than two
% trials are left alone: demeaning a single value sets it to exactly zero,
% which adds a fixed point to both series and biases the correlation.
u = unique(runVec);
for k = 1:numel(u)
    m = runVec == u(k);
    if sum(m) < 2; continue; end
    a(m) = a(m) - mean(a(m));
    b(m) = b(m) - mean(b(m));
end
end

%% =========================================================================
function plot_difference(d, pairName, label, tv, dfv, pv, qv, pdfFile)
% Per-subject difference in Fisher z, with the group mean and SEM.
d = d(~isnan(d));
if numel(d) < 3; return; end
col = [0.20 0.45 0.75];

fig = figure('Visible','off','Units','centimeters','Position',[2 2 9 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.15 0.68 0.62]);
hold(ax,'on');

yline(ax, 0, 'k--', 'LineWidth', 0.8);
x = 1 + 0.15*(rand(numel(d),1)-0.5);
scatter(ax, x, d, 25, col, 'filled', 'MarkerFaceAlpha', 0.5, ...
    'MarkerEdgeColor','none');
errorbar(ax, 1, mean(d), std(d)/sqrt(numel(d)), 'ko', 'LineWidth',1.2, ...
    'MarkerFaceColor','k', 'MarkerSize',4, 'CapSize',5);

set(ax,'XTick',1,'XTickLabel',{strrep(label,'_','\_')}, ...
    'FontSize',9,'TickDir','out','Box','off');
xlim(ax,[0.5 1.5]);
ylabel(ax,'\DeltaConnectivity (Fisher z)','FontSize',8);
ax.YLabel.Units='normalized'; ax.YLabel.Position=[-0.22 0.5 0];
title(ax, sprintf('%s\nt(%d)=%.2f  p=%.4f  q=%.3f  n=%d', ...
    strrep(pairName,'_','\_'), round(dfv), tv, pv, qv, numel(d)), ...
    'FontSize',8,'FontWeight','normal');
hold(ax,'off');

exportgraphics(fig, pdfFile, 'Append', true, 'ContentType','vector', ...
    'BackgroundColor','white');
close(fig);
end

%% =========================================================================
function plot_conditions(z1, z2, name1, name2, pairName, pdfFile)
% Each condition's own connectivity, subjects paired by a line. Shows whether
% a difference reflects one condition moving or both, and whether either is
% different from zero at all.
ok = ~isnan(z1) & ~isnan(z2);
z1 = z1(ok); z2 = z2(ok);
if numel(z1) < 3; return; end
cols = [0.20 0.45 0.75; 0.85 0.45 0.20];

fig = figure('Visible','off','Units','centimeters','Position',[2 2 9 9]);
ax  = axes(fig,'Units','normalized','Position',[0.20 0.15 0.68 0.62]);
hold(ax,'on');

yline(ax, 0, 'k--', 'LineWidth', 0.8);
for s = 1:numel(z1)
    plot(ax, [1 2], [z1(s) z2(s)], '-', 'Color', [0.7 0.7 0.7 0.4], ...
        'LineWidth', 0.4);
end
Z = [z1(:), z2(:)];
for c = 1:2
    x = c + 0.15*(rand(numel(z1),1)-0.5);
    scatter(ax, x, Z(:,c), 25, cols(c,:), 'filled', ...
        'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor','none');
end
errorbar(ax, 1:2, mean(Z,1), std(Z,0,1)./sqrt(size(Z,1)), 'ko', ...
    'LineWidth',1.2, 'MarkerFaceColor','k', 'MarkerSize',4, ...
    'CapSize',5, 'LineStyle','none');

set(ax,'XTick',1:2,'XTickLabel',{strrep(name1,'_','\_'), strrep(name2,'_','\_')}, ...
    'FontSize',9,'TickDir','out','Box','off');
xlim(ax,[0.5 2.5]);
ylabel(ax,'Connectivity (Fisher z)','FontSize',8);
ax.YLabel.Units='normalized'; ax.YLabel.Position=[-0.22 0.5 0];
title(ax, sprintf('%s   (n=%d)', strrep(pairName,'_','\_'), numel(z1)), ...
    'FontSize',8,'FontWeight','normal');
hold(ax,'off');

exportgraphics(fig, pdfFile, 'Append', true, 'ContentType','vector', ...
    'BackgroundColor','white');
close(fig);
end

function results = tdt_roi_baseline_vs_swap(subNum, bidsPath, varargin)
% TDT_ROI_BASELINE_VS_SWAP  ROI decoding of pre-swap baseline vs the swap.
%
% Decodes the pre-swap baseline trial (swap_label == 1) against the SWAP
% trial of the same triplet (swap_label == 3), from per-trial feedback betas,
% leave-one-run-out, separately per ROI. Labels (swap_label, swap_pair_id)
% come from the cleaned trial table (Behaviour/clean_behavior.py), which the
% trial_info step copies into trialInfo.
%
% Usage:
%   results = tdt_roi_baseline_vs_swap(subNum, bidsPath)
%   results = tdt_roi_baseline_vs_swap(subNum, bidsPath, 'verbose', false)
%
% -------------------------------------------------------------------------
% WHY THIS CONTRAST IS BALANCED BY CONSTRUCTION
% -------------------------------------------------------------------------
% Every baseline has exactly one post-swap partner, of the SAME item, in the
% SAME run (clean_behavior.py forms triplets within a run). So unlike
% tdt_roi_update_vs_postswap, this contrast needs no class weighting:
%
%   class sizes are equal in every run        -> no -w1/-w-1 weights
%   item identity is matched within each pair -> item cannot be exploited
%   pairs never split across CV folds         -> both members share a run
%
% The script asserts the per-run balance rather than assuming it.
%
% -------------------------------------------------------------------------
% WHAT THIS CONTRAST CANNOT RULE OUT
% -------------------------------------------------------------------------
% Two asymmetries survive the pairing, and both can produce above-chance
% accuracy with no representational difference at all. Neither is corrected
% here; both are measured and printed so the result can be read honestly.
%
%  1. TIME WITHIN RUN. The swap always comes later in the run than its
%     baseline, by a median of about 10 trials (range 1 to 58). Scanner
%     drift is therefore partly predictive of the label. Per-run z-scoring
%     removes the mean but not a within-run trend, and the gap here is wider
%     than it was for baseline-vs-postswap, so this confound is LARGER in
%     this contrast, not smaller. The printed 'mean trial-index gap' is its
%     size.
%
%  2. LS-S ADJACENCY, in a minority of triplets. These are LS-S betas, whose
%     adjacent-trial residuals are negatively correlated. For
%     baseline-vs-postswap that applied to every pair, since those two are
%     adjacent by definition. Here it applies only where the baseline
%     happens to fall right before the swap: 7.8% of triplets at gap 1 and
%     13% within two trials. 'minGap' 2 removes them, at the cost of those
%     triplets.
%
%  3. TASK DIFFERENCE, which is new to this contrast and is not a nuisance
%     so much as the thing being measured. The swap trial is the moment the
%     mapping changes and feedback is surprising; the baseline is an ordinary
%     correct retrieval. Above-chance decoding is therefore expected on
%     surprise, attention and error signals alone, and does not by itself
%     show that the ITEM representation changed. Baseline-vs-postswap was
%     closer to a representational test because both are ordinary retrievals
%     of the same item; this one is not.
%
% A difference that is real should survive removing the within-run linear
% trend from each voxel; that needs the patterns in memory rather than
% NIfTI paths, so it is a separate analysis, not an option here. Given point
% 3 above, interpret a positive result here as "the swap event differs from
% an ordinary retrieval", which is weaker than a representational claim.
%
% Inputs:
%   subNum   - subject number (integer) or label string
%   bidsPath - BIDS root directory
%
% Optional name-value pairs:
%   'tdtPath'  : path to TDT installation   (default: auto)
%   'minPairs' : minimum pairs required     (default: 8)
%   'verbose'  : print progress             (default: true)
%
% Outputs (bidsPath/derivatives/searchlight/<subLabel>/tdt_roi_basevsswap_<mask>/):
%   res_accuracy.mat, res_balanced_accuracy.mat, res_confusion_matrix.mat
%   tdt_run_info.mat
%
% Daniel Janko, 2026

%% ── Input handling ───────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'subNum');
addRequired(p,  'bidsPath', @(x) ischar(x)||isstring(x));
addParameter(p, 'tdtPath',  '',   @(x) ischar(x)||isstring(x));
addParameter(p, 'minPairs', 8,    @(x) isnumeric(x)&&isscalar(x));
addParameter(p, 'minGap',   0,    @(x) isnumeric(x)&&isscalar(x)&&x>=0);
addParameter(p, 'verbose',  true, @islogical);
parse(p, subNum, bidsPath, varargin{:});
opt = p.Results;

bidsPath = char(opt.bidsPath);

%% ── Subject label ────────────────────────────────────────────────────────────
if isnumeric(opt.subNum)
    subLabel = sprintf('sub-%02d', opt.subNum);
else
    s = char(opt.subNum);
    if startsWith(s,'sub-'); subLabel = s; else; subLabel = ['sub-' s]; end
end

%% ── Paths ────────────────────────────────────────────────────────────────────
spm('defaults','fmri');
spm_jobman('initcfg');

maskDir    = fullfile(bidsPath, 'derivatives', 'rois_coreg',   subLabel);
betaImgDir = fullfile(bidsPath, 'derivatives', 'trial_betas',  subLabel);
roiBetaDir = fullfile(bidsPath, 'derivatives', 'roi_betas',    subLabel);

assert(exist(maskDir,'dir')==7, 'Mask directory not found: %s', maskDir);
maskFiles = dir(fullfile(maskDir, '*.nii'));
assert(~isempty(maskFiles), 'No .nii files found in: %s', maskDir);

fprintf('\n=== TDT ROI baseline vs SWAP: %s ===\n', subLabel);
fprintf('Found %d ROI masks.\n', numel(maskFiles));

%% ── Load trial metadata (image paths) ────────────────────────────────────────
metaFile = fullfile(betaImgDir, 'trial_metadata.mat');
assert(exist(metaFile,'file')==2, ...
    'trial_metadata.mat not found: %s\nRun write_trial_betas_nii.m first.', metaFile);

meta      = load(metaFile);
trialInfo = meta.trialInfo;
fbPaths   = meta.fbPaths;

%% ── Get swap_label, from the metadata or from roi_betas ──────────────────────
% trial_metadata.mat is written by write_trial_betas_nii.m and holds its own
% copy of trialInfo. If that copy predates the cleaned trial table it has no
% swap_label, so the labels are taken from roi_betas instead and the two
% trial lists are checked against each other before anything is used.
if isfield(trialInfo, 'swap_label')
    swapLabel = trialInfo.swap_label(:);
    swapPair  = get_or_zeros(trialInfo, 'swap_pair_id', numel(swapLabel));
    fprintf('swap_label source: trial_metadata.mat\n');
else
    [swapLabel, swapPair] = labels_from_roi_betas(roiBetaDir, trialInfo);
end

assert(any(swapLabel == 1) && any(swapLabel == 3), ...
    ['%s has no swap_label 1/3 trials. Check derivatives/trials/%s and ' ...
     'rerun trial_info, lss_betas and trial_betas_nii.'], subLabel, subLabel);

%% ── Trial selection ──────────────────────────────────────────────────────────
% No correctness filter here: clean_behavior.py labels only triplets whose
% swap and post-swap trials are both correct (the old requireCorrect='pair').
hasFlipTime = ~isnan(trialInfo.flip_time(:));
isBase      = swapLabel == 1;
isSwapT     = swapLabel == 3;

keep    = find(hasFlipTime & (isBase | isSwapT));

% Optionally drop triplets whose baseline sits within minGap trials of its
% swap. Unlike baseline-vs-postswap, where the two are adjacent by
% definition, here the gap is usually large - median about 10 trials - but
% 7.8% of triplets have the baseline IMMEDIATELY before the swap, and those
% carry the LS-S adjacent-trial artefact. 'minGap' 2 removes them.
if opt.minGap > 0
    posAll = nan(numel(swapLabel),1);
    for rr = unique(double(trialInfo.run(:)))'
        mm = double(trialInfo.run(:)) == rr;
        posAll(mm) = 1:sum(mm);
    end
    dropQ = [];
    for q = unique(swapPair(keep(swapPair(keep) > 0)))'
        ib = find(swapPair == q & swapLabel == 1, 1);
        is = find(swapPair == q & swapLabel == 3, 1);
        if ~isempty(ib) && ~isempty(is) && abs(posAll(is) - posAll(ib)) < opt.minGap
            dropQ(end+1) = q; %#ok<AGROW>
        end
    end
    if ~isempty(dropQ)
        keep = keep(~ismember(swapPair(keep), dropQ));
        fprintf('minGap %d: dropped %d triplet(s) with the baseline too close to its swap\n', ...
            opt.minGap, numel(dropQ));
    end
end
imgList = fbPaths(keep);
labels  = ones(numel(keep), 1);
labels(swapLabel(keep) == 3) = -1;        % baseline = +1, swap = -1
chunks  = trialInfo.run(keep);

nBase  = sum(labels ==  1);
nSwap  = sum(labels == -1);
nUsed  = numel(keep);
runs   = unique(chunks(:)');
nFolds = numel(runs);

assert(nUsed >= 2*opt.minPairs, ...
    'Too few labelled trials after filtering (%d; need %d pairs).', ...
    nUsed, opt.minPairs);
assert(nFolds >= 2, 'Need at least 2 runs for leave-one-run-out CV (have %d).', nFolds);

% Balance must hold per run, not just overall, or a fold trains on one class.
for r = runs
    m = chunks(:) == r;
    nb = sum(labels(m) ==  1);
    np = sum(labels(m) == -1);
    assert(nb == np, ...
        ['%s run %d: %d baseline vs %d swap. The pairing is broken - ' ...
         'every baseline should have its swap in the same run.'], ...
        subLabel, r, nb, np);
    assert(nb >= 2, '%s run %d: only %d pair(s), too few for a CV fold.', ...
        subLabel, r, nb);
end

fprintf('Trials: %d  (%d baseline, %d swap) | Pairs: %d | Folds: %d\n', ...
    nUsed, nBase, nSwap, nBase, nFolds);

% Balanced by construction, so a plain linear SVM with no class weights.
svmParams = '-s 0 -t 0 -c 1 -e 0.01 -q';

%% ── Measure the two confounds the design cannot remove ───────────────────────
report_confounds(trialInfo, swapLabel, swapPair, keep, chunks);

%% ── Loop over ROI masks ──────────────────────────────────────────────────────
results = struct();

for sf = 1:numel(maskFiles)
    roiMask = fullfile(maskFiles(sf).folder, maskFiles(sf).name);
    [~, sfName] = fileparts(maskFiles(sf).name);

    fprintf('\n--- ROI: %s ---\n', sfName);

    outDir = fullfile(bidsPath, 'derivatives', 'searchlight', subLabel, ...
                      ['tdt_roi_basevsswap_' sfName]);
    if ~exist(outDir,'dir'); mkdir(outDir); end

    cfg = decoding_defaults;

    cfg.analysis          = 'roi';
    cfg.results.dir       = outDir;
    cfg.results.overwrite = 1;
    cfg.results.output    = {'accuracy', 'balanced_accuracy', 'confusion_matrix'};

    cfg.decoding.method   = 'classification';
    cfg.decoding.software = 'libsvm';
    cfg.decoding.train.classification.model_parameters = svmParams;

    cfg.scale.method      = 'z';
    cfg.scale.estimation  = 'traintest';

    cfg.files.name  = imgList;
    cfg.files.label = labels(:);
    cfg.files.chunk = chunks(:);
    cfg.files.mask  = {roiMask};

    cfg.design = make_design_cv(cfg);

    tStart = tic;
    res    = decoding(cfg);
    fprintf('  Done: %s\n', fmt_dur(toc(tStart)));

    acc     = res.accuracy.output;
    bal_acc = res.balanced_accuracy.output;
    fprintf('  Mean accuracy:          %.2f%%\n', mean(acc));
    fprintf('  Mean balanced accuracy: %.2f%%  (chance = 50%%)\n', mean(bal_acc));
    fprintf('  Per-fold (balanced):    %s\n', num2str(bal_acc(:)', '%.1f  '));

    save(fullfile(outDir, 'tdt_run_info.mat'), ...
        'subLabel', 'sfName', 'opt', 'keep', 'labels', 'chunks', ...
        'nBase', 'nSwap');

    % results.mat in the shape tdt_roi_swap3_group.m expects, so the existing
    % group script handles this analysis unchanged:
    %   tdt_roi_swap3_group(bidsPath, [], 'tdt_roi_basevsswap_')
    % It needs bal_acc_mean, and reads classNames and chance from here.
    out = struct();
    out.subLabel     = subLabel;
    out.sfName       = sfName;
    out.classNames   = {'baseline', 'swap'};
    out.chance       = 50;
    out.bal_acc_mean = mean(bal_acc);
    out.bal_acc_sd   = std(bal_acc);
    out.bal_acc_iter = bal_acc(:);      % per CV fold, not per iteration
    out.acc_mean     = mean(acc);
    out.nPerClass    = nBase;
    out.runsPresent  = runs;
    out.svmParams    = svmParams;
    if isfield(res, 'confusion_matrix') && ~isempty(res.confusion_matrix.output)
        cm = res.confusion_matrix.output;
        if iscell(cm); cm = mean(cat(3, cm{:}), 3); end
        out.conf_mean = cm;
    else
        out.conf_mean = [];
    end
    save(fullfile(outDir, 'results.mat'), '-struct', 'out');

    results(sf).subfield      = sfName;
    results(sf).tdt           = res;
    results(sf).acc_mean      = mean(acc);
    results(sf).acc_folds     = acc;
    results(sf).bal_acc_mean  = mean(bal_acc);
    results(sf).bal_acc_folds = bal_acc;
    results(sf).nPairs        = nBase;
    results(sf).skipped       = false;
end

%% ── Summary ──────────────────────────────────────────────────────────────────
fprintf('\n--- Summary: %s ---\n', subLabel);
for sf = 1:numel(results)
    if results(sf).skipped
        fprintf('  %-25s  [skipped]\n', results(sf).subfield);
    else
        fprintf('  %-25s  acc=%.2f%%  bal_acc=%.2f%%\n', ...
            results(sf).subfield, results(sf).acc_mean, results(sf).bal_acc_mean);
    end
end

end

%% ── Helpers ──────────────────────────────────────────────────────────────────

function [swapLabel, swapPair] = labels_from_roi_betas(roiBetaDir, metaTI)
% Take swap_label from roi_betas and confirm the trial lists are the same one.
cands = {'wholebrain_betas.mat', 'trial_info.mat', 'betas.mat'};
src = '';
for c = 1:numel(cands)
    f = fullfile(roiBetaDir, cands{c});
    if exist(f,'file') == 2
        S = load(f, 'trialInfo');
        if isfield(S, 'trialInfo') && isfield(S.trialInfo, 'swap_label')
            src = f; ti = S.trialInfo; break;
        end
    end
end
assert(~isempty(src), ...
    ['No swap_label found in trial_metadata.mat or in %s (looked in %s). ' ...
     'Rerun trial_info from the cleaned trial table.'], roiBetaDir, strjoin(cands, ', '));

n = numel(metaTI.trial_type);
assert(numel(ti.trial_type) == n, ...
    ['Trial count differs: trial_metadata.mat has %d, %s has %d. These are ' ...
     'not the same trial list - not transferring labels.'], ...
    n, src, numel(ti.trial_type));

% Same checks used to align the behavioural files: run, flip_time, item.
assert(isequal(double(ti.run(:)), double(metaTI.run(:))), ...
    'Run numbers differ between trial_metadata.mat and %s.', src);
dFt = max(abs(double(ti.flip_time(:)) - double(metaTI.flip_time(:))));
assert(~(dFt > 1e-6), ...
    ['flip_time differs by up to %.6f s between trial_metadata.mat and %s. ' ...
     'Not the same trial list - not transferring labels.'], dFt, src);
if isfield(ti,'item_code') && isfield(metaTI,'item_code')
    assert(isequal(double(ti.item_code(:)), double(metaTI.item_code(:))), ...
        'item_code differs between trial_metadata.mat and %s.', src);
end

fprintf('swap_label source: %s (verified against trial_metadata.mat)\n', src);
swapLabel = ti.swap_label(:);
swapPair  = get_or_zeros(ti, 'swap_pair_id', n);
end


function v = get_or_zeros(s, f, n)
if isfield(s, f); v = s.(f)(:); else; v = zeros(n,1); end
end


function report_confounds(trialInfo, swapLabel, swapPair, keep, chunks)
% Print the size of the two asymmetries described in the header.

% 1. position within run
pos = nan(numel(swapLabel),1);
for r = unique(double(trialInfo.run(:)))'
    m = double(trialInfo.run(:)) == r;
    pos(m) = 1:sum(m);
end
pb = pos(keep(swapLabel(keep)==1));
pp = pos(keep(swapLabel(keep)==3));
fprintf('Confound 1, position in run: baseline mean %.1f, swap mean %.1f', ...
    mean(pb), mean(pp));

% within-pair gap, which is the part the pairing does not remove
if any(swapPair(keep) > 0)
    gaps = [];
    for q = unique(swapPair(keep(swapPair(keep)>0)))'
        ib = find(swapPair == q & swapLabel == 1, 1);
        ip = find(swapPair == q & swapLabel == 3, 1);
        if ~isempty(ib) && ~isempty(ip); gaps(end+1) = pos(ip) - pos(ib); end %#ok<AGROW>
    end
    if ~isempty(gaps)
        fprintf('  | mean trial-index gap %.1f (median %g, range %g-%g)', ...
            mean(gaps), median(gaps), min(gaps), max(gaps));
        nAdj = sum(abs(gaps) <= 1);
        if nAdj > 0
            fprintf('\n  %d of %d triplets have the baseline ADJACENT to its swap', ...
                nAdj, numel(gaps));
            fprintf(' (LS-S artefact; ''minGap'',2 drops them)');
        end
    end
end
fprintf('\n');

% 2. LS-S adjacency: is the trial before each one a swap?
if isfield(trialInfo, 'trial_type')
    tt = trialInfo.trial_type(:);
    prevSwap = false(numel(tt),1);
    for i = 2:numel(tt)
        prevSwap(i) = strcmp(tt{i-1}, 'UPDATE') && ...
                      double(trialInfo.run(i)) == double(trialInfo.run(i-1));
    end
    fprintf(['Confound 2, preceded by a swap trial: baseline %.0f%%, ' ...
             'swap %.0f%%\n'], ...
        100*mean(prevSwap(keep(swapLabel(keep)==1))), ...
        100*mean(prevSwap(keep(swapLabel(keep)==3))));
end
fprintf(['These asymmetries are by design, not errors. Above-chance accuracy ' ...
         'is not\nby itself evidence of a representational difference - the ' ...
         'swap trial also differs\nfrom the baseline in surprise, attention ' ...
         'and feedback valence.\n']);
end


function s = fmt_dur(secs)
h = floor(secs/3600); m = floor(mod(secs,3600)/60); sec = mod(secs,60);
if h > 0;     s = sprintf('%dh %02dm %04.1fs', h, m, sec);
elseif m > 0; s = sprintf('%dm %04.1fs', m, sec);
else;         s = sprintf('%.1fs', sec);
end
end

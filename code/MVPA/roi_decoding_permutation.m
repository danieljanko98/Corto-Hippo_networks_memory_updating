function results = roi_decoding_permutation(subNum, bidsPath, varargin)
% ROI_DECODING_PERMUTATION  Permutation null for baseline-vs-swap ROI decoding.
%
% Runs the real decoding and then nPerm label-shuffled repetitions, directly
% on the ROI patterns rather than through TDT's NIfTI pipeline. Default ROIs
% are DG_L and DG_R.
%
% Usage
%   results = roi_decoding_permutation('sub-ky43', '/data/projects/mega')
%   results = roi_decoding_permutation(sub, bids, 'nPerm', 1000, ...
%                                      'rois', {'DG_L','DG_R'})
%
% -------------------------------------------------------------------------
% WHY NOT tdt_roi_swap_permutation
% -------------------------------------------------------------------------
% That script shuffles labels across the whole trial list:
%     perm_labels = labels(randperm(numel(labels)));
% Here every baseline has its swap in the SAME run, so the real analysis has
% exactly equal classes in every run. A free shuffle leaves runs unbalanced,
% so the null folds differ structurally from the real ones and the null is
% not a null for this analysis. It also writes one subfolder per permutation
% and reloads NIfTIs each time, which for 1000 x 25 subjects is hours.
%
% Working from wholebrain_betas.mat with the classifier in memory gives the
% same numbers in minutes.
%
% -------------------------------------------------------------------------
% HOW THE LABELS ARE SHUFFLED - 'permScheme'
% -------------------------------------------------------------------------
%   'within_run' (default) shuffle labels WITHIN each run. Keeps the equal
%                split per run, so every null fold has the same structure as
%                the real one. This is "shuffle into two equal groups" done
%                per run rather than over the whole session.
%
%   'pairflip'   for each triplet, decide at random which member gets +1.
%                The most targeted null for paired data: item, run, trial
%                count and class balance are all held exactly, and only the
%                baseline/swap identity is destroyed. 2^nPairs possible
%                assignments. Use this if a reviewer asks what else differs
%                between the groups - the answer is nothing.
%
%   'free'       shuffle across the whole trial list, as the old script did.
%                Included for comparison only; it does not preserve per-run
%                balance.
%
% -------------------------------------------------------------------------
% THE CLASSIFIER
% -------------------------------------------------------------------------
% Linear SVM, C = 1, leave-one-run-out, features z-scored using the TRAINING
% fold's mean and SD and applied to the test fold. That matches the TDT
% configuration in tdt_roi_baseline_vs_swap (-s 0 -t 0 -c 1, cfg.scale 'z'
% with 'traintest'). Accuracy is BALANCED accuracy, the mean of the two
% class recalls, which is what the group scripts aggregate.
%
% Observed and permuted accuracies use identical code, so any residual
% difference from TDT affects both equally and cancels in the p-value.
%
% OPTIONS
%   'rois'       default {'DG_L','DG_R'}
%   'nPerm'      default 1000
%   'permScheme' 'within_run' (default) | 'pairflip' | 'free'
%   'contrast'   'baseline_vs_swap' (default) | 'baseline_vs_postswap'
%   'seed'       base RNG seed; the subject label is mixed in so different
%                subjects do not share a shuffle sequence   (default 1)
%   'minVoxels'  default 10
%   'verbose'    default true
%
% OUTPUT
%   derivatives/roi_decoding_perm/<subLabel>/roi_decoding_perm_<tag>.mat
%     obsAcc   [nROI x 1]        balanced accuracy, real labels
%     nullAcc  [nROI x nPerm]    balanced accuracy, shuffled labels
%     p        [nROI x 1]        (1 + #{null >= obs}) / (1 + nPerm)
%
% Daniel Janko, 2026

%% ── Options ──────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p,  'subNum');
addRequired(p,  'bidsPath',   @(x) ischar(x)||isstring(x));
addParameter(p, 'rois',       {'DG_L','DG_R'}, @iscell);
addParameter(p, 'nPerm',      1000, @(x) isnumeric(x)&&isscalar(x)&&x>=99);
addParameter(p, 'permScheme', 'within_run', ...
    @(x) any(strcmpi(x,{'within_run','pairflip','free'})));
addParameter(p, 'contrast',   'baseline_vs_swap', ...
    @(x) any(strcmpi(x,{'baseline_vs_swap','baseline_vs_postswap'})));
addParameter(p, 'seed',       1,    @isnumeric);
addParameter(p, 'minVoxels',  10,   @isnumeric);
% Folder holding the ROI masks (<roi>_mask.nii); SUB is replaced by the
% subject label. Default derivatives/rois_coreg/<sub>.
addParameter(p, 'maskDir',    '',   @(x) ischar(x)||isstring(x));
addParameter(p, 'verbose',    true, @islogical);
parse(p, subNum, bidsPath, varargin{:});
opt = p.Results;
bidsPath = char(opt.bidsPath);

if isnumeric(opt.subNum)
    subLabel = sprintf('sub-%02d', opt.subNum);
else
    s = char(opt.subNum);
    if startsWith(s,'sub-'); subLabel = s; else; subLabel = ['sub-' s]; end
end

switch lower(opt.contrast)
    case 'baseline_vs_swap',     otherLab = 3; tag = 'basevsswap';
    case 'baseline_vs_postswap', otherLab = 2; tag = 'basevspost';
end

betaFile = fullfile(bidsPath,'derivatives','roi_betas', subLabel,'wholebrain_betas.mat');
outDir   = fullfile(bidsPath,'derivatives','roi_decoding_perm', subLabel);
if ~exist(outDir,'dir'); mkdir(outDir); end
assert(exist(betaFile,'file')==2, 'wholebrain_betas.mat not found: %s', betaFile);

%% ── Load ─────────────────────────────────────────────────────────────────
B  = load(betaFile, 'betaFB','maskLinIdx','trialInfo');
ti = B.trialInfo;
assert(isfield(ti,'swap_label') && isfield(ti,'swap_pair_id'), ...
    ['trialInfo has no swap_label / swap_pair_id. It predates the cleaned ' ...
     'trial table: rerun trial_info and lss_betas.']);

lab  = double(ti.swap_label(:));
pair = double(ti.swap_pair_id(:));
run  = double(ti.run(:));

keep   = find(lab == 1 | lab == otherLab);
y      = ones(numel(keep),1);
y(lab(keep) == otherLab) = -1;      % baseline = +1
chunks = run(keep);
pid    = pair(keep);

runs   = unique(chunks)';
assert(numel(runs) >= 2, '%s: need >= 2 runs, found %d.', subLabel, numel(runs));
for r = runs
    m = chunks == r;
    assert(sum(y(m)==1) == sum(y(m)==-1), ...
        '%s run %d: classes not balanced (%d vs %d).', ...
        subLabel, r, sum(y(m)==1), sum(y(m)==-1));
    assert(sum(m) >= 4, '%s run %d: only %d trials.', subLabel, r, sum(m));
end

%% ── ROIs ─────────────────────────────────────────────────────────────────
% Masks are looked up by name in one folder: <maskDir>/<roi>_mask.nii (or
% <roi>.nii). This replaces the former lookup through the roiSpec block of
% rsa_content_similarity.m, which made this analysis depend on RSA code.
maskDir = strrep(char(opt.maskDir), 'SUB', subLabel);
if isempty(maskDir)
    maskDir = fullfile(bidsPath, 'derivatives', 'rois_coreg', subLabel);
end
roiNames = {}; roiFiles = {};
for k = 1:numel(opt.rois)
    cand = {[opt.rois{k} '_mask.nii'], [opt.rois{k} '.nii']};
    hit = '';
    for c = 1:numel(cand)
        if exist(fullfile(maskDir, cand{c}), 'file') == 2
            hit = fullfile(maskDir, cand{c}); break;
        end
    end
    if isempty(hit)
        warning('%s: mask for ROI %s not found in %s - skipped.', subLabel, opt.rois{k}, maskDir);
        continue;
    end
    roiNames{end+1} = opt.rois{k}; roiFiles{end+1} = hit; %#ok<AGROW>
end
assert(~isempty(roiNames), 'None of %s could be found in %s.', strjoin(opt.rois,', '), maskDir);

if opt.verbose
    fprintf('\n=== %s  permutation decoding (%s) ===\n', subLabel, tag);
    fprintf('trials %d (%d per class) | runs %s | scheme %s | nPerm %d\n', ...
        numel(keep), sum(y==1), num2str(runs), lower(opt.permScheme), opt.nPerm);
end

%% ── Run ──────────────────────────────────────────────────────────────────
% Seed from the base seed and the subject label, so parallel jobs on
% different subjects do not reuse the same shuffle sequence.
rng(opt.seed + sum(double(subLabel)), 'twister');

nROI = numel(roiNames);
obsAcc  = nan(nROI,1);
nullAcc = nan(nROI, opt.nPerm);
nVox    = nan(nROI,1);
pVal    = nan(nROI,1);

for k = 1:nROI
    Y = read_roi_mask(roiFiles{k});
    if isempty(Y); warning('Could not read %s; skipped.', roiNames{k}); continue; end
    [~, vpos] = ismember(find(Y(:) > 0), B.maskLinIdx);
    vpos = vpos(vpos > 0);
    if numel(vpos) < opt.minVoxels
        warning('%s has %d voxels (< %d); skipped.', roiNames{k}, numel(vpos), opt.minVoxels);
        continue;
    end
    nVox(k) = numel(vpos);

    X = B.betaFB(vpos, keep)';              % [nTrials x nVox]
    good = all(isfinite(X), 1);
    X = X(:, good);
    if size(X,2) < opt.minVoxels; continue; end

    obsAcc(k) = cv_balacc(X, y, chunks);

    tStart = tic;
    for q = 1:opt.nPerm
        yp = shuffle_labels(y, chunks, pid, opt.permScheme);
        nullAcc(k,q) = cv_balacc(X, yp, chunks);
    end
    pVal(k) = (1 + sum(nullAcc(k,:) >= obsAcc(k))) / (1 + opt.nPerm);

    if opt.verbose
        fprintf(['%-8s %5d vox | observed %.2f%% | null mean %.2f%% ' ...
                 '(95th %.2f%%) | p = %.4f | %.0fs\n'], ...
            roiNames{k}, nVox(k), obsAcc(k), mean(nullAcc(k,:),'omitnan'), ...
            prctile(nullAcc(k,:), 95), pVal(k), toc(tStart));
    end
end

% The null mean should sit at 50%. If it does not, the shuffling is not
% destroying the association the way it should, and the p-value is suspect.
for k = find(~isnan(obsAcc))'
    nm = mean(nullAcc(k,:), 'omitnan');
    if abs(nm - 50) > 2
        warning(['%s: null mean is %.2f%%, not ~50%%. The permutation is ' ...
            'biased - check permScheme and the per-run balance.'], roiNames{k}, nm);
    end
end

%% ── Save ─────────────────────────────────────────────────────────────────
results = struct();
results.subLabel   = subLabel;
results.roiLabels  = roiNames;
results.roiFiles   = roiFiles;
results.nVoxels    = nVox;
results.obsAcc     = obsAcc;
results.nullAcc    = nullAcc;
results.p          = pVal;
results.nPerm      = opt.nPerm;
results.permScheme = lower(opt.permScheme);
results.contrast   = lower(opt.contrast);
results.nTrials    = numel(keep);
results.nPerClass  = sum(y==1);
results.runs       = runs;
results.opts       = opt;

outFile = fullfile(outDir, sprintf('roi_decoding_perm_%s.mat', tag));
save(outFile, 'results', '-v7.3');
if opt.verbose; fprintf('\nSaved: %s\n', outFile); end
end


%% =========================================================================
function yp = shuffle_labels(y, chunks, pid, scheme)
switch lower(scheme)
    case 'within_run'
        % Permute inside each run, so the equal split per run is preserved.
        yp = y;
        for r = unique(chunks)'
            m = find(chunks == r);
            yp(m) = y(m(randperm(numel(m))));
        end
    case 'pairflip'
        % One coin flip per triplet decides which member is +1.
        yp = y;
        q = unique(pid(pid > 0))';
        flip = rand(1, numel(q)) < 0.5;
        for i = 1:numel(q)
            if flip(i); m = pid == q(i); yp(m) = -y(m); end
        end
    case 'free'
        yp = y(randperm(numel(y)));
end
end


%% =========================================================================
function acc = cv_balacc(X, y, chunks)
% Leave-one-run-out linear SVM; returns mean balanced accuracy over folds.
runs = unique(chunks)';
fold = nan(numel(runs),1);
for i = 1:numel(runs)
    te = chunks == runs(i);
    tr = ~te;
    if numel(unique(y(tr))) < 2 || ~any(te); continue; end

    % z-score on the TRAINING fold, apply to both. Estimating on all trials
    % would leak test information into the scaling.
    mu = mean(X(tr,:), 1);
    sd = std(X(tr,:), 0, 1);
    sd(sd == 0 | ~isfinite(sd)) = 1;
    Xtr = (X(tr,:) - mu) ./ sd;
    Xte = (X(te,:) - mu) ./ sd;

    try
        mdl  = fitcsvm(Xtr, y(tr), 'KernelFunction','linear', ...
                       'BoxConstraint', 1, 'Standardize', false);
        pred = predict(mdl, Xte);
    catch
        continue;
    end

    yt = y(te);
    r1 = mean(pred(yt ==  1) ==  1);
    r2 = mean(pred(yt == -1) == -1);
    fold(i) = 100 * mean([r1 r2], 'omitnan');
end
acc = mean(fold, 'omitnan');
end

function T = run_betaseries_pair_batch(bidsPath, varargin)
% RUN_BETASERIES_PAIR_BATCH  plot_betaseries_pair over a set of ROI pairs.
%
% Two ways to choose the pairs:
%
%   'mode','auto'  (default) every ROI pair x contrast of the main beta-series
%                  analysis that passes 'selectBy' < 'alpha' in its results
%                  table (betaseries_roi_connectivity.xlsx, sheet Contrasts).
%                  Nothing is typed in: the figures follow the results.
%
%   'mode','list'  the pairs in a CSV file ('listFile') with columns
%                  roiA, roiB, condA, condB and, optionally, expected_dz and
%                  expected_n. ROI names must be written exactly as the beta
%                  series store them (see the 'pair' column of the results
%                  table). The default list is config/betaseries_pairs.csv,
%                  the 19 pairs previously copied into this script.
%
% In both modes the per-subject values are read from the main analysis
% ('resultsFile'), so each figure shows exactly the values that were tested.
% If that file does not exist (list mode only), the pair is recomputed by
% run_betaseries_roi_connectivity with the options passed through.
%
% Usage
%   T = run_betaseries_pair_batch('/data/projects/mega')
%   T = run_betaseries_pair_batch(bids, 'mode', 'list')
%   T = run_betaseries_pair_batch(bids, 'selectBy', 'p_unc')     % uncorrected
%   T = run_betaseries_pair_batch(bids, 'dryRun', true)          % list only
%
% Options
%   'mode'        'auto' | 'list'                                 ('auto')
%   'resultsFile' main results workbook
%                 (derivatives/betaseries_connectivity/betaseries_roi_connectivity.xlsx)
%   'listFile'    CSV for list mode (<code>/config/betaseries_pairs.csv)
%   'selectBy'    'q_FDR' | 'p_unc'   column used in auto mode    ('q_FDR')
%   'alpha'       threshold for selectBy                          (0.05)
%   'maxPairs'    at most this many pairs, smallest p first        (Inf)
%   'only'        one contrast, e.g. 'UPDATE_minus_NOUPDATE'      ('')
%   'maskDirs'    passed to plot_betaseries_pair (recompute only)
%   'outputDir'   derivatives/betaseries_connectivity/pairs_<mode>
%   'dryRun'      print the plan and stop                          (false)
%   'continueOnError'  keep going if one pair throws               (true)
%   anything else is passed straight to plot_betaseries_pair
%
% Daniel Janko, 2026

%% ── Options ──────────────────────────────────────────────────────────────
p = inputParser;
p.KeepUnmatched = true;
addRequired(p,  'bidsPath');
addParameter(p, 'mode',        'auto', @(x) any(strcmpi(x, {'auto','list'})));
addParameter(p, 'resultsFile', '',     @(x) ischar(x)||isstring(x));
addParameter(p, 'listFile',    '',     @(x) ischar(x)||isstring(x));
addParameter(p, 'selectBy',    'q_FDR', @(x) any(strcmpi(x, {'q_FDR','p_unc'})));
addParameter(p, 'alpha',       0.05,   @isnumeric);
addParameter(p, 'maxPairs',    Inf,    @isnumeric);
addParameter(p, 'only',        '',     @(x) ischar(x)||isstring(x));
addParameter(p, 'maskDirs',    {},     @iscell);
addParameter(p, 'outputDir',   '',     @(x) ischar(x)||isstring(x));
addParameter(p, 'dryRun',      false,  @islogical);
addParameter(p, 'continueOnError', true, @islogical);
parse(p, bidsPath, varargin{:});
opt = p.Results;
passThrough = unmatched_pairs(p.Unmatched);
bidsPath = char(opt.bidsPath);
mode = lower(char(opt.mode));

resultsFile = char(opt.resultsFile);
if isempty(resultsFile)
    resultsFile = fullfile(bidsPath, 'derivatives', 'betaseries_connectivity', ...
        'betaseries_roi_connectivity.xlsx');
end
haveResults = exist(resultsFile, 'file') == 2;

outDir = char(opt.outputDir);
if isempty(outDir)
    outDir = fullfile(bidsPath, 'derivatives', 'betaseries_connectivity', ['pairs_' mode]);
end
if ~exist(outDir, 'dir'); mkdir(outDir); end

%% ── The pair list ────────────────────────────────────────────────────────
switch mode
    case 'auto'
        assert(haveResults, ['Auto mode needs the main analysis results:\n  %s\n' ...
            'Run run_betaseries_roi_connectivity first.'], resultsFile);
        R = readtable(resultsFile, 'Sheet', 'Contrasts', 'TextType', 'char');
        crit = R.(char(opt.selectBy));
        sel  = find(~isnan(crit) & crit < opt.alpha);
        [~, o] = sort(R.p_unc(sel));
        sel = sel(o);
        P = cell(numel(sel), 4);
        for k = 1:numel(sel)
            rois  = strsplit(R.pair{sel(k)}, '--');
            conds = strsplit(R.contrast{sel(k)}, '_minus_');
            P(k,:) = {rois{1}, rois{2}, conds{1}, conds{2}};
        end
        expDz = nan(size(P,1),1); expN = nan(size(P,1),1);
        fprintf('Auto mode: %d pair x contrast combination(s) with %s < %g in\n  %s\n', ...
            size(P,1), char(opt.selectBy), opt.alpha, resultsFile);
    case 'list'
        listFile = char(opt.listFile);
        if isempty(listFile)
            listFile = fullfile(fileparts(fileparts(mfilename('fullpath'))), ...
                'config', 'betaseries_pairs.csv');
        end
        assert(exist(listFile, 'file') == 2, 'Pair list not found: %s', listFile);
        L = readtable(listFile, 'TextType', 'char', 'Delimiter', ',');
        need = {'roiA','roiB','condA','condB'};
        assert(all(ismember(need, L.Properties.VariableNames)), ...
            'Pair list needs columns %s: %s', strjoin(need, ', '), listFile);
        P = [L.roiA, L.roiB, L.condA, L.condB];
        expDz = nan(height(L),1); expN = nan(height(L),1);
        if ismember('expected_dz', L.Properties.VariableNames); expDz = L.expected_dz; end
        if ismember('expected_n',  L.Properties.VariableNames); expN  = L.expected_n;  end
        fprintf('List mode: %d pair(s) from %s\n', size(P,1), listFile);
end

contrastOf = cellfun(@(a,b) sprintf('%s_minus_%s', a, b), ...
    P(:,3), P(:,4), 'UniformOutput', false);
idx = (1:size(P,1))';
if ~isempty(char(opt.only))
    idx = idx(strcmp(contrastOf, char(opt.only)));
end
if numel(idx) > opt.maxPairs; idx = idx(1:opt.maxPairs); end

%% ── Plan ─────────────────────────────────────────────────────────────────
fprintf('\n=== beta-series pair batch (%s) ===\n', mode);
fprintf('pairs to run : %d\n', numel(idx));
fprintf('output       : %s\n', outDir);
fprintf('values from  : %s\n', ternary(haveResults, resultsFile, 'recomputed per pair'));
for k = 1:numel(idx)
    q = idx(k);
    fprintf('  %2d. %-40s %-40s %-9s vs %-9s\n', k, P{q,1}, P{q,2}, P{q,3}, P{q,4});
end
if isempty(idx)
    fprintf('No pairs selected - no figures.\n');
end
if opt.dryRun || isempty(idx)
    T = table();
    writetable(table({mode}, {resultsFile}, 0, 'VariableNames', ...
        {'mode','resultsFile','n_pairs'}), fullfile(outDir, 'pair_batch_log.csv'));
    return;
end

%% ── Loop ─────────────────────────────────────────────────────────────────
extra = {};
if haveResults; extra = {'resultsFile', resultsFile}; end
if ~isempty(opt.maskDirs); extra = [extra, {'maskDirs', opt.maskDirs}]; end
rows = {};
for k = 1:numel(idx)
    q = idx(k);
    roiA = P{q,1}; roiB = P{q,2}; cA = P{q,3}; cB = P{q,4};
    fprintf('\n---------- [%d/%d] %s -- %s : %s vs %s ----------\n', ...
        k, numel(idx), roiA, roiB, cA, cB);
    pairOut = fullfile(outDir, sprintf('%s_minus_%s', cA, cB));
    if ~exist(pairOut, 'dir'); mkdir(pairOut); end
    status = "ok"; msg = "";
    try
        plot_betaseries_pair(bidsPath, roiA, roiB, cA, cB, ...
            'outputDir', pairOut, extra{:}, passThrough{:});
    catch ME
        status = "failed"; msg = string(ME.message);
        if opt.continueOnError
            fprintf(2, '  FAILED: %s\n', ME.message);
        else
            rethrow(ME);
        end
    end
    rows(end+1,:) = {sprintf('%s_minus_%s', cA, cB), ...
        sprintf('%s--%s', roiA, roiB), cA, cB, expN(q), ...
        expDz(q), char(status), char(msg), pairOut}; %#ok<AGROW>
end
T = cell2table(rows, 'VariableNames', {'contrast','pair','condA','condB', ...
    'expected_n','expected_dz','status','message','outputDir'});
nFail = sum(strcmp(T.status, 'failed'));
fprintf('\n=== done: %d run, %d failed ===\n', height(T), nFail);
logFile = fullfile(outDir, 'pair_batch_log.csv');
writetable(T, logFile);
fprintf('Log: %s\n', logFile);
end

%% =========================================================================
function c = unmatched_pairs(u)
fn = fieldnames(u);
c = cell(1, 2*numel(fn));
for k = 1:numel(fn)
    c{2*k-1} = fn{k};
    c{2*k}   = u.(fn{k});
end
end

function o = ternary(c, a, b)
if c; o = a; else; o = b; end
end

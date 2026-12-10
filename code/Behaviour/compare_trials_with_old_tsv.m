function summary = compare_trials_with_old_tsv(bidsPath, varargin)
% COMPARE_TRIALS_WITH_OLD_TSV  Check the cleaned trial tables against the old inputs.
%
% Run this once on the cluster, after copying the cleaned tables to
% <bidsPath>/derivatives/trials/ and BEFORE rerunning the trial_info step
% (which archives the old trial_info.mat). It only reads and writes a report.
%
% Per participant and run it compares
%   1. the old transposed event TSVs in rawdata/<sub>/func/ (what the GLMs
%      and the single-trial models used until now) with the new table:
%      trial counts, onset differences, trial types, and for every row of
%      the old file the column of the new table it matches best. This shows
%      what each old row held (e.g. row 9: selection time or steps) and
%      whether onsets are identical or shifted.
%   2. the old swap labels in derivatives/roi_betas/<sub>/trial_info.mat
%      (from label_swap_baseline_trials + add_swap_labels) with the new
%      swap_label column.
%
% Usage:
%   compare_trials_with_old_tsv('/data/projects/mega')
%   compare_trials_with_old_tsv('/data/projects/mega', 'subjects', {'sub-on70'})
%
% Output, in <bidsPath>/derivatives/trials_check/ (or 'outDir'):
%   runs.tsv         one line per participant x run
%   row_mapping.tsv  one line per participant x run x old row
%   labels.tsv       one line per participant
%   summary.txt      the overall picture (also printed)
%
% Daniel Janko, 2026

p = inputParser;
addRequired(p, 'bidsPath');
addParameter(p, 'subjects', {});
addParameter(p, 'outDir', '');
addParameter(p, 'tol', 1e-3);        % absolute tolerance (s for times)
parse(p, bidsPath, varargin{:});
opt = p.Results;
bidsPath = char(bidsPath);

here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here), 'utils'));     % load_trials

outDir = char(opt.outDir);
if isempty(outDir); outDir = fullfile(bidsPath, 'derivatives', 'trials_check'); end
if exist(outDir, 'dir') ~= 7; mkdir(outDir); end

subs = cellstr(opt.subjects);
if isempty(opt.subjects)
    d = dir(fullfile(bidsPath, 'derivatives', 'trials', 'sub-*'));
    subs = {d([d.isdir]).name};
end
for s = 1:numel(subs)
    if ~strncmp(subs{s}, 'sub-', 4); subs{s} = ['sub-' subs{s}]; end
end
assert(~isempty(subs), 'No participants in %s.', ...
    fullfile(bidsPath, 'derivatives', 'trials'));

runRows = {};   % participant, run, run_type, old_file, n_old, n_new,
                % flip_offset_median, flip_offset_range, cue_offset_median,
                % cue_offset_range, item_code_agree, trial_type_agree, note
mapRows = {};   % participant, run, run_type, old_row, best_column, agree,
                % second_column, second_agree
labRows = {};   % participant, source, n_compared, old_1, new_1, old_2, new_2,
                % old_3, new_3, n_changed, note

for s = 1:numel(subs)
    sub = subs{s};
    fprintf('%s\n', sub);
    try
        T = load_trials(bidsPath, sub);
    catch ME
        runRows(end+1, :) = {sub, NaN, '', '', NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
                             ['no trial table: ' ME.message]}; %#ok<AGROW>
        continue;
    end
    isNum   = varfun(@isnumeric, T, 'OutputFormat', 'uniform');
    numCols = setdiff(T.Properties.VariableNames(isNum), {'run'}, 'stable');
    funcDir = fullfile(bidsPath, 'rawdata', sub, 'func');

    %% 1. old event TSVs
    for run = 1:6
        try
            [rr, mm] = compare_run(T, numCols, funcDir, sub, run, opt.tol);
        catch ME
            rr = {sub, run, '', '', NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
                  ['error: ' ME.message]};
            mm = {};
        end
        runRows(end+1, :) = rr; %#ok<AGROW>
        if ~isempty(mm); mapRows = [mapRows; mm]; end %#ok<AGROW>
    end

    %% 2. old swap labels
    try
        labRows(end+1, :) = compare_labels(T, bidsPath, sub); %#ok<AGROW>
    catch ME
        labRows(end+1, :) = {sub, '', NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ...
                             ['error: ' ME.message]}; %#ok<AGROW>
    end
end

%% Write the tables
runVars = {'participant', 'run', 'run_type', 'old_file', 'n_old', 'n_new', ...
           'flip_offset_median', 'flip_offset_range', 'cue_offset_median', ...
           'cue_offset_range', 'item_code_agree', 'trial_type_agree', 'note'};
mapVars = {'participant', 'run', 'run_type', 'old_row', 'best_column', 'agree', ...
           'second_column', 'second_agree'};
labVars = {'participant', 'source', 'n_compared', 'old_baseline', 'new_baseline', ...
           'old_postswap', 'new_postswap', 'old_swap', 'new_swap', 'n_changed', 'note'};
RT = cell2table(runRows, 'VariableNames', runVars);
writetable(RT, fullfile(outDir, 'runs.tsv'), 'FileType', 'text', 'Delimiter', '\t');
if ~isempty(mapRows)
    MT = cell2table(mapRows, 'VariableNames', mapVars);
    writetable(MT, fullfile(outDir, 'row_mapping.tsv'), 'FileType', 'text', 'Delimiter', '\t');
else
    MT = cell2table(cell(0, numel(mapVars)), 'VariableNames', mapVars);
end
LT = cell2table(labRows, 'VariableNames', labVars);
writetable(LT, fullfile(outDir, 'labels.tsv'), 'FileType', 'text', 'Delimiter', '\t');

%% Summary
L = {};
L{end+1} = sprintf('Cleaned trial tables vs old inputs, %s', datestr(now, 'yyyy-mm-dd HH:MM'));
L{end+1} = sprintf('Participants: %d   output: %s', numel(subs), outDir);
L{end+1} = '';
cmp = ~isnan(RT.n_old) & ~isnan(RT.n_new) & RT.n_old > 0 & RT.n_new > 0;
L{end+1} = sprintf('Runs compared: %d', sum(cmp));
L{end+1} = sprintf('Runs with different trial counts: %d', sum(cmp & RT.n_old ~= RT.n_new));
L{end+1} = sprintf('Runs only in the old TSVs: %d   only in the new table: %d', ...
    sum(RT.n_old > 0 & ~(RT.n_new > 0)), sum(RT.n_new > 0 & ~(RT.n_old > 0)));
same = cmp & RT.n_old == RT.n_new;
L{end+1} = sprintf('flip_time: largest |median difference| %.4f s, largest spread %.4f s', ...
    max([0; abs(RT.flip_offset_median(same))]), max([0; RT.flip_offset_range(same)]));
L{end+1} = sprintf('cue_onset_time: largest |median difference| %.4f s, largest spread %.4f s', ...
    max([0; abs(RT.cue_offset_median(same & ~isnan(RT.cue_offset_median)))]), ...
    max([0; RT.cue_offset_range(same & ~isnan(RT.cue_offset_range))]));
L{end+1} = sprintf('Runs where item_code differs on any trial: %d', ...
    sum(same & RT.item_code_agree < 1));
L{end+1} = sprintf('Runs where trial_type differs on any trial: %d', ...
    sum(same & RT.trial_type_agree < 1));
L{end+1} = '';
L{end+1} = 'What each old row held (best-matching column; runs where it is best; median share of trials that agree):';
for rt = {'training', 'swap'}
    M = MT(strcmp(MT.run_type, rt{1}), :);
    if isempty(M); continue; end
    for r = unique(M.old_row)'
        Mr = M(M.old_row == r, :);
        [cols, ~, k] = unique(Mr.best_column);
        cnt = accumarray(k, 1);
        [~, o] = sort(cnt, 'descend');
        parts = arrayfun(@(i) sprintf('%s (%d runs, %.3f)', cols{o(i)}, cnt(o(i)), ...
            median(Mr.agree(k == o(i)))), 1:min(3, numel(o)), 'UniformOutput', false);
        L{end+1} = sprintf('  %-8s row %2d: %s', rt{1}, r, strjoin(parts, '; ')); %#ok<AGROW>
    end
end
L{end+1} = '';
ok = ~isnan(LT.n_compared);
L{end+1} = sprintf('Swap labels compared for %d participants (old trial_info.mat found).', sum(ok));
L{end+1} = sprintf('  baseline (1): old %d, new %d   post-swap (2): old %d, new %d   swap (3): old %d, new %d', ...
    sum(LT.old_baseline(ok)), sum(LT.new_baseline(ok)), sum(LT.old_postswap(ok)), ...
    sum(LT.new_postswap(ok)), sum(LT.old_swap(ok)), sum(LT.new_swap(ok)));
L{end+1} = sprintf('  trials whose label changed: %d (participants affected: %d)', ...
    sum(LT.n_changed(ok)), sum(LT.n_changed(ok) > 0));
L{end+1} = '';
L{end+1} = 'Details: runs.tsv, row_mapping.tsv, labels.tsv.';

fid = fopen(fullfile(outDir, 'summary.txt'), 'w');
fprintf(fid, '%s\n', L{:});
fclose(fid);
fprintf('\n%s\n', L{:});
summary = struct('runs', RT, 'rowMapping', MT, 'labels', LT);
end

%% ── Helpers ──────────────────────────────────────────────────────────────────

function [rr, mm] = compare_run(T, numCols, funcDir, sub, run, tol)
N = sortrows(T(T.run == run, :), 'run_trial_idx');
nNew = height(N);
runType = '';
if nNew > 0
    runType = 'swap';
    if all(strcmp(N.trial_type, 'TRAIN')); runType = 'training'; end
end
rr = {sub, run, runType, '', NaN, nNew, NaN, NaN, NaN, NaN, NaN, NaN, ''};
mm = {};

f = find_old_tsv(funcDir, sub, run);
if isempty(f)
    rr{13} = 'no old event TSV';
    return;
end
[~, fn, fe] = fileparts(f);
rr{4} = [fn fe];
raw = readmatrix(f, 'FileType', 'text', 'Delimiter', '\t', ...
    'TreatAsMissing', {'n/a', 'NA', ''});
nOld = size(raw, 2);
rr{5} = nOld;
if isempty(runType)
    runType = 'swap';
    if size(raw, 1) == 3; runType = 'training'; end
    rr{3} = runType;
end
if nNew == 0
    rr{13} = 'run missing in the new table';
    return;
end
if nOld ~= nNew
    rr{13} = sprintf('trial counts differ (old %d, new %d); trials not compared', nOld, nNew);
    return;
end

% every old row against every numeric column of the new table
for r = 1:size(raw, 1)
    a  = raw(r, :)';
    sc = zeros(1, numel(numCols));
    for c = 1:numel(numCols)
        sc(c) = agree_share(a, double(N.(numCols{c})), tol);
    end
    [v, o] = sort(sc, 'descend');
    mm(end+1, :) = {sub, run, runType, r, numCols{o(1)}, v(1), numCols{o(2)}, v(2)}; %#ok<AGROW>
end

% onsets
d = raw(2, :)' - N.flip_time;
d = d(~isnan(d));
if ~isempty(d); rr{7} = median(d); rr{8} = max(d) - min(d); end
if strcmp(runType, 'swap') && size(raw, 1) >= 6
    d = raw(6, :)' - N.cue_onset_time;
    d = d(~isnan(d));
    if ~isempty(d); rr{9} = median(d); rr{10} = max(d) - min(d); end
end
rr{11} = agree_share(raw(3, :)', N.item_code, tol);

% trial types: the old rule applied to the old rows
if strcmp(runType, 'training')
    oldType = repmat({'TRAIN'}, nOld, 1);
elseif size(raw, 1) >= 5
    oldType = old_trial_types(raw(5, :)', raw(4, :)');
else
    oldType = {};
end
if ~isempty(oldType)
    rr{12} = mean(strcmp(oldType, N.trial_type));
end
end

function f = find_old_tsv(funcDir, sub, run)
f = '';
pats = {sprintf('%s_task-mega_run-%02d_*.tsv', sub, run), ...
        sprintf('%s_task-mega_run-%d_*.tsv', sub, run)};
for k = 1:numel(pats)
    c = dir(fullfile(funcDir, pats{k}));
    if ~isempty(c)
        f = fullfile(c(1).folder, c(1).name);
        return;
    end
end
end

function t = old_trial_types(swapOcc, acc)
% load_output_tsv rule: UPDATE = swap; POST_SWAP = trial after a correct
% UPDATE (unless itself a swap); NOUPDATE otherwise.
n = numel(swapOcc);
t = repmat({'NOUPDATE'}, n, 1);
for i = 1:n
    if swapOcc(i) == 1
        t{i} = 'UPDATE';
    elseif i > 1 && swapOcc(i-1) == 1 && acc(i-1) == 1
        t{i} = 'POST_SWAP';
    end
end
end

function s = agree_share(a, b, tol)
% Share of trials on which old value a and new value b agree. Both missing
% agrees, and so does old -1 against new missing (the old files coded
% "never" as -1).
if numel(a) ~= numel(b); s = NaN; return; end
m = abs(a - b) <= tol | (isnan(a) & isnan(b)) | (a == -1 & isnan(b));
s = mean(m);
end

function row = compare_labels(T, bidsPath, sub)
row = {sub, '', NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ''};
roiDir = fullfile(bidsPath, 'derivatives', 'roi_betas', sub);
cands  = {'trial_info.mat', 'wholebrain_betas.mat'};
ti = [];
for k = 1:numel(cands)
    f = fullfile(roiDir, cands{k});
    if exist(f, 'file') ~= 2; continue; end
    S = load(f, 'trialInfo');
    if isfield(S, 'trialInfo') && isfield(S.trialInfo, 'swap_label')
        ti = S.trialInfo; row{2} = cands{k}; break;
    end
end
if isempty(ti)
    row{11} = 'no old trialInfo with swap_label';
    return;
end
if isfield(ti, 'grid_distance')
    row{11} = 'trialInfo already rebuilt from the new table; nothing to compare';
    return;
end
oldKey = double(ti.run(:)) * 1000 + double(ti.run_trial_idx(:));
newKey = T.run * 1000 + T.run_trial_idx;
[~, io, in] = intersect(oldKey, newKey);
o = double(ti.swap_label(:)); o = o(io);
n = T.swap_label(in);
o(isnan(o)) = 0; n(isnan(n)) = 0;
row(3:10) = {numel(io), sum(o == 1), sum(n == 1), sum(o == 2), sum(n == 2), ...
             sum(o == 3), sum(n == 3), sum(o ~= n)};
if numel(io) ~= numel(oldKey) || numel(in) ~= numel(newKey)
    row{11} = sprintf('trial lists differ: old %d, new %d, common %d', ...
        numel(oldKey), numel(newKey), numel(io));
end
end

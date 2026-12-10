function T = pipeline_summary(cfg)
% PIPELINE_SUMMARY  Collect every status line written by run_step into one
% table: derivatives/pipeline_logs/pipeline_summary.tsv (one row per step x
% participant, plus one per group step), and print the counts per step.
%
% Status values: ok | partial (some sub-analyses failed) | skipped (inputs
% missing) | failed. 'message' gives the reason; the full console output is
% in pipeline_logs/<step>/<participant>.log.
%
% Daniel Janko, 2026

if nargin < 1; cfg = mega_config(); end
files = dir(fullfile(cfg.logs, '*', '*.tsv'));
rows = {};
for k = 1:numel(files)
    txt = strsplit(strtrim(fileread(fullfile(files(k).folder, files(k).name))), {'\r\n', '\n'});
    for j = 2:numel(txt)
        c = strsplit(txt{j}, '\t', 'CollapseDelimiters', false);
        if numel(c) < 6; c(end+1:6) = {''}; end
        rows(end+1, :) = c(1:6); %#ok<AGROW>
    end
end
if isempty(rows)
    fprintf('No status files under %s\n', cfg.logs);
    T = table();
    return;
end
T = cell2table(rows, 'VariableNames', {'step','participant','status','message','seconds','finished'});

% Order rows by pipeline order
order = {'preprocess','coregister','smooth','segment','subfields','trial_info', ...
    'glm_univariate','glm_parametric','normalise_contrasts','gm_mask', ...
    'group_univariate','group_parametric','functional_rois','cluster_reports', ...
    'lss_betas','trial_betas_nii','lsa_betas','lss_roi_extract', ...
    'mvpa_decode','group_mvpa','group_roi_activation','distance_coding', ...
    'connectivity','plots','summary'};
[~, pos] = ismember(T.step, order);
pos(pos == 0) = numel(order) + 1;
[~, o] = sortrows([pos, (1:height(T))']);
T = T(o, :);

out = fullfile(cfg.logs, 'pipeline_summary.tsv');
writetable(T, out, 'FileType', 'text', 'Delimiter', '\t');

fprintf('\n%-22s %5s %8s %8s %7s\n', 'step', 'ok', 'partial', 'skipped', 'failed');
for s = unique(T.step, 'stable')'
    m = strcmp(T.step, s{1});
    fprintf('%-22s %5d %8d %8d %7d\n', s{1}, sum(m & strcmp(T.status, 'ok')), ...
        sum(m & strcmp(T.status, 'partial')), sum(m & strcmp(T.status, 'skipped')), ...
        sum(m & strcmp(T.status, 'failed')));
end
bad = ~strcmp(T.status, 'ok');
if any(bad)
    fprintf('\nNot ok:\n');
    B = T(bad, :);
    for r = 1:height(B)
        fprintf('  %-20s %-14s %-8s %s\n', B.step{r}, B.participant{r}, B.status{r}, B.message{r});
    end
end
fprintf('\nSummary written: %s\n', out);
end

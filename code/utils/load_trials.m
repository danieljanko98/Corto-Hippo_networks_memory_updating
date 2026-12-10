function out = load_trials(bidsPath, subLabel, runNum)
% LOAD_TRIALS  The cleaned trial table of one participant.
%
%   T  = load_trials(bidsPath, subLabel)          whole table (MATLAB table)
%   ev = load_trials(bidsPath, subLabel, runNum)  one run, as an events struct
%
% Reads <bidsPath>/derivatives/trials/<sub>/<sub>_trials.tsv, written by
% Behaviour/clean_behavior.py from the raw behavioural files. Every analysis
% takes its behavioural information from this table; nothing reads the raw
% behavioural files or the old transposed event TSVs any more.
%
% The events struct (one run) has the fields the analysis scripts used from
% the old reader (load_output_tsv.m), with the same meaning:
%   flip_time, cue_onset_time, duration, trial_type, item_code, itemName,
%   stimCategory, block, session, accuracy, swap_occurred, missed_swap, rt,
%   steps_stim1, n_trials, run_num
% One exception: 'steps' is now the real step count. The old reader filled
% 'steps' from row 9 of the event TSV, which held selection time; selection
% time is now the field selection_time.
% plus every other column of the table under its own name, e.g.
%   selection_time, response_time, correct_position, selected_position,
%   swap_feedback, swap_partner, grid_distance, same_row,
%   similarity_V1, similarity_V2, similarity_V4, similarity_IT,
%   swap_label, swap_pair_id, swap_role, run_trial_idx, trial_number
% Numeric fields are double column vectors (missing = NaN), text fields are
% cellstr columns (missing = '').
%
% Daniel Janko, 2026

bidsPath = char(bidsPath);
if isnumeric(subLabel)
    subLabel = sprintf('sub-%02d', subLabel);
else
    subLabel = char(subLabel);
    if ~strncmp(subLabel, 'sub-', 4); subLabel = ['sub-' subLabel]; end
end

f = fullfile(bidsPath, 'derivatives', 'trials', subLabel, [subLabel '_trials.tsv']);
assert(exist(f, 'file') == 2, ...
    ['Cleaned trial table not found: %s\n' ...
     'Run Behaviour/clean_behavior.py locally and copy its output folder to ' ...
     'derivatives/trials/.'], f);

textCols = {'participant', 'run_type', 'category', 'item', 'trial_type', ...
            'swap_partner', 'swap_role'};
opts = detectImportOptions(f, 'FileType', 'text', 'Delimiter', '\t');
vn   = opts.VariableNames;
txt  = intersect(textCols, vn, 'stable');
num  = setdiff(vn, textCols, 'stable');
opts = setvartype(opts, txt, 'char');
opts = setvartype(opts, num, 'double');
opts = setvaropts(opts, num, 'TreatAsMissing', {'n/a', 'NA', ''});
T = readtable(f, opts);
for k = 1:numel(txt)
    v = T.(txt{k});
    v(strcmp(v, 'n/a')) = {''};
    T.(txt{k}) = v;
end
need = {'run', 'run_trial_idx', 'trial_type', 'flip_time', 'cue_onset_time'};
assert(all(ismember(need, T.Properties.VariableNames)), ...
    '%s lacks column(s): %s', f, strjoin(need(~ismember(need, T.Properties.VariableNames)), ', '));

if nargin < 3 || isempty(runNum)
    out = sortrows(T, {'run', 'run_trial_idx'});
    return;
end

R = T(T.run == runNum, :);
assert(height(R) > 0, '%s: no trials for run %d in %s.', subLabel, runNum, f);
R = sortrows(R, 'run_trial_idx');
n = height(R);

ev = struct();
ev.n_trials = n;
for k = 1:numel(vn)
    c = vn{k};
    v = R.(c);
    ev.(c) = v(:);
end
% Names the analysis scripts know from the old reader
ev.rt           = R.response_time;
ev.itemName     = R.item;
ev.stimCategory = R.category;
ev.session      = R.block;
ev.run_num      = repmat(runNum, n, 1);
out = ev;
end

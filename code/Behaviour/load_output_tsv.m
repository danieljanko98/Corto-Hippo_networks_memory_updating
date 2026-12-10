function events = load_output_tsv(tsvFile, runType, runNum)
% LOAD_OUTPUT_TSV  Parse the Memory Game (MEGA) output TSV files.
%
% Files are stored in TRANSPOSED format:
%   rows = variables, columns = data points (trials).
% There are NO column or row headers.
%
% -------------------------------------------------------------------------
% FILE FORMATS
% -------------------------------------------------------------------------
%
%   Training files (runs 1 and 4):
%     Row 1: block          — sub-block index within run
%     Row 2: flip_time      — card-flip onset (s from run start)
%     Row 3: item_code      — item identity (integer 1–10)
%
%   Swapping files (runs 2, 3, 5, 6):
%     Row  1: session        — sub-block index
%     Row  2: flip_time      — card-flip / feedback onset (s)
%     Row  3: item_code      — identity of the cued item (integer 1–10)
%     Row  4: accuracy       — 1 = correct, 0 = incorrect
%     Row  5: swap_occurred  — 1 = swap trial (UPDATE), 0 = regular
%     Row  6: cue_onset_time — cue presentation onset (s)
%     Row  7: missed_swap    — 1 = swap occurred but not detected
%     Row  8: rt             — reaction time (s, cue → response)
%     Row  9: steps          — presentations of this item since its last swap
%                              event (counting primary AND partner items).
%                              0  = this IS the swap trial (UPDATE)
%                              1+ = post-swap presentations of this item
%                              -1 = NaN: item never involved in any swap yet
%     Row 10: steps_stim1   — absolute trial distance since this item's last
%                              swap involvement (all-trial counter, not just
%                              presentations of this item).
%                              0  = swap trial; 1+ = trials elapsed;
%                              -1 = NaN: never involved
%
% -------------------------------------------------------------------------
% TRIAL TYPE LABELS (swapping files)
% -------------------------------------------------------------------------
%
%   UPDATE    : swap_occurred == 1
%   POST_SWAP : trial immediately following a correct UPDATE trial
%               (swap_occurred(t-1) == 1  AND  accuracy(t-1) == 1)
%               If the trial itself is also a swap, UPDATE takes priority.
%   NOUPDATE  : all other trials
%
% -------------------------------------------------------------------------
% STIMULUS CATEGORIES
% -------------------------------------------------------------------------
%
%   Runs 1–3: Animals   (item codes 1–10)
%     1=dolphin  2=camel   3=lion     4=crab    5=possum
%     6=kangaroo 7=beaver  8=butterfly 9=starfish 10=alpaca
%
%   Runs 4–6: Fruits    (item codes 1–10)
%     1=kiwi     2=raisin  3=plum     4=orange  5=banana
%     6=blackberry 7=apple 8=mango    9=coconut 10=watermelon
%
%   The same integer codes 1–10 are reused in both halves. Always combine
%   stimCategory + item_code (or use itemName) as the unique item identifier.
%
% -------------------------------------------------------------------------
% USAGE
% -------------------------------------------------------------------------
%
%   events = load_output_tsv(tsvFile, 'training', runNum)
%   events = load_output_tsv(tsvFile, 'swap',     runNum)
%
% Inputs:
%   tsvFile  - full path to the TSV file (string)
%   runType  - 'training' | 'swap'
%              If omitted or empty, inferred from row count.
%   runNum   - run number (integer 1–6) used to determine stimulus category.
%              If omitted or empty, stimCategory defaults to 'Unknown'.
%
% Output — struct with fields (column vectors unless noted):
%   .flip_time       [nT×1]   feedback / card-flip onset (s)
%   .cue_onset_time  [nT×1]   cue onset (= flip_time for training)
%   .item_code       [nT×1]   1–10
%   .itemName        {nT×1}   stimulus name ('beaver', 'kiwi', …)
%   .stimCategory    {nT×1}   'Animals' | 'Fruits' | 'Unknown'
%   .block           [nT×1]   sub-block index
%   .trial_type      {nT×1}   'TRAIN'|'UPDATE'|'POST_SWAP'|'NOUPDATE'
%                            POST_SWAP = trial after correct swap (swap_occurred(t-1)==1 & accuracy(t-1)==1)
%                            UPDATE takes priority if trial is itself a swap
%   .duration        [nT×1]   3 s (training) | 0 (swap)
%   .accuracy        [nT×1]   1/0/NaN
%   .swap_occurred   [nT×1]   1/0/NaN
%   .missed_swap     [nT×1]   1/0/NaN
%   .rt              [nT×1]   NaN for training
%   .steps           [nT×1]   NaN for training; -1 encoded as NaN
%   .steps_stim1     [nT×1]   NaN for training; -1 encoded as NaN
%   .n_trials        scalar
%
% Authors: Daniel Janko
% Date: 2026

%% -------------------------------------------------------------------------
%  Validate inputs
%% -------------------------------------------------------------------------

if ~exist(tsvFile, 'file')
    error('TSV file not found: %s', tsvFile);
end

if nargin < 3 || isempty(runNum)
    runNum = NaN;
end

%% -------------------------------------------------------------------------
%  Stimulus category and item name lookup tables
%% -------------------------------------------------------------------------

animalNames = {'dolphin','camel','lion','crab','possum', ...
               'kangaroo','beaver','butterfly','starfish','alpaca'};
fruitNames  = {'kiwi','raisin','plum','orange','banana', ...
               'blackberry','apple','mango','coconut','watermelon'};

if ~isnan(runNum) && runNum >= 1 && runNum <= 3
    stimCategory = 'Animals';
    nameTable    = animalNames;
elseif ~isnan(runNum) && runNum >= 4 && runNum <= 6
    stimCategory = 'Fruits';
    nameTable    = fruitNames;
else
    stimCategory = 'Unknown';
    nameTable    = {};
    if ~isnan(runNum)
        warning('Unexpected runNum=%d. Expected 1–6. stimCategory set to ''Unknown''.', runNum);
    end
end

%% -------------------------------------------------------------------------
%  Load raw numeric data  (rows = variables, columns = trials)
%% -------------------------------------------------------------------------

raw = readmatrix(tsvFile, 'FileType', 'text', 'Delimiter', '\t', ...
    'TreatAsMissing', {'n/a', 'NA', ''});

[nRows, nCols] = size(raw);
nTrials = nCols;

%% -------------------------------------------------------------------------
%  Infer run type from row count if not provided
%% -------------------------------------------------------------------------

if nargin < 2 || isempty(runType)
    if nRows == 3
        runType = 'training';
    elseif nRows >= 9
        runType = 'swap';
    else
        error('Cannot infer run type from %d rows. Expected 3 (training) or 10 (swap).', nRows);
    end
end

%% -------------------------------------------------------------------------
%  Parse by run type
%% -------------------------------------------------------------------------

events             = struct();
events.n_trials    = nTrials;
events.stimCategory = repmat({stimCategory}, nTrials, 1);

switch lower(runType)

    % -----------------------------------------------------------------
    case 'training'

        if nRows < 3
            error('Training file must have ≥3 rows; found %d.', nRows);
        end

        events.block          = raw(1, :)';
        events.flip_time      = raw(2, :)';
        events.item_code      = raw(3, :)';

        events.cue_onset_time = events.flip_time;
        events.duration       = repmat(3.0, nTrials, 1);
        events.trial_type     = repmat({'TRAIN'}, nTrials, 1);

        % Fields absent in training
        events.accuracy      = nan(nTrials, 1);
        events.swap_occurred = nan(nTrials, 1);
        events.missed_swap   = nan(nTrials, 1);
        events.rt            = nan(nTrials, 1);
        events.steps         = nan(nTrials, 1);
        events.steps_stim1   = nan(nTrials, 1);

    % -----------------------------------------------------------------
    case 'swap'

        if nRows < 10
            error(['Swap file must have 10 rows; found %d.\n' ...
                   'Expected rows: session, flip_time, item_code, accuracy, ' ...
                   'swap_occurred, cue_onset_time, missed_swap, rt, steps, steps_stim1.'], nRows);
        end

        events.session        = raw(1, :)';
        events.flip_time      = raw(2, :)';
        events.item_code      = raw(3, :)';
        events.accuracy       = raw(4, :)';
        events.swap_occurred  = raw(5, :)';
        events.cue_onset_time = raw(6, :)';
        events.missed_swap    = raw(7, :)';
        events.rt             = raw(8, :)';

        % steps and steps_stim1: -1 in the file encodes "NaN" (never swapped)
        raw_steps         = raw(9, :)';
        raw_steps_stim1   = raw(10, :)';
        events.steps      = double(raw_steps);
        events.steps_stim1 = double(raw_steps_stim1);
        events.steps(raw_steps      == -1) = NaN;
        events.steps_stim1(raw_steps_stim1 == -1) = NaN;

        % Duration: 0 (stick function at cue onset) for swap trials
        events.duration = zeros(nTrials, 1);

        % Sub-block field (mirrors session column)
        events.block = events.session;

        %% Assign trial types
        %
        % UPDATE    : swap_occurred == 1
        % POST_SWAP : trial immediately following a correct UPDATE trial
        %             (swap_occurred(t-1)==1 AND accuracy(t-1)==1)
        %             UPDATE takes priority if the trial itself is also a swap.
        % NOUPDATE  : everything else

        trial_type = repmat({'NOUPDATE'}, nTrials, 1);

        % First pass: label all UPDATE trials
        for t = 1:nTrials
            if events.swap_occurred(t) == 1
                trial_type{t} = 'UPDATE';
            end
        end

        % Second pass: label POST_SWAP (only if not itself an UPDATE)
        for t = 2:nTrials
            if events.swap_occurred(t-1) == 1 && events.accuracy(t-1) == 1
                if ~strcmp(trial_type{t}, 'UPDATE')
                    trial_type{t} = 'POST_SWAP';
                end
            end
        end

        events.trial_type = trial_type;

    otherwise
        error('Unknown runType: ''%s''. Use ''training'' or ''swap''.', runType);
end

%% -------------------------------------------------------------------------
%  Item name lookup (applies to both run types)
%% -------------------------------------------------------------------------

if isempty(nameTable)
    events.itemName = repmat({'unknown'}, nTrials, 1);
else
    events.itemName = cell(nTrials, 1);
    for t = 1:nTrials
        code = events.item_code(t);
        if ~isnan(code) && code >= 1 && code <= numel(nameTable)
            events.itemName{t} = nameTable{code};
        else
            events.itemName{t} = sprintf('code%d', code);
        end
    end
end

%% -------------------------------------------------------------------------
%  Sanity checks
%% -------------------------------------------------------------------------

if any(events.cue_onset_time < 0)
    warning('%d trials with negative cue_onset_time in %s.', ...
        sum(events.cue_onset_time < 0), tsvFile);
end

% Report trial type counts
types = unique(events.trial_type);
for i = 1:numel(types)
    n = sum(strcmp(events.trial_type, types{i}));
    fprintf('    %s: %d\n', types{i}, n);
end

end

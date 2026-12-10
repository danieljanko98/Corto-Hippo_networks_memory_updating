function T = export_update_betas_distance(bidsPath, varargin)
% EXPORT_UPDATE_BETAS_DISTANCE  CSV of single-trial betas and swap distance.
%
% One row per UPDATE (swap) trial per ROI per participant, with the
% single-trial beta and the grid distance between the two swapped items.
%
% Usage
%   T = export_update_betas_distance('/data/projects/mega')
%   T = export_update_betas_distance(bids, 'rois', {'CA1_L','CA1_R','DG_L'})
%   T = export_update_betas_distance(bids, 'format', 'wide')
%
% -------------------------------------------------------------------------
% IT DOES NOT RECOMPUTE THE DISTANCE
% -------------------------------------------------------------------------
% run_tail_distance_modulation already extracts exactly this: its 'Trials'
% sheet holds participant, roi, beta, distance and same_row, one row per
% correct UPDATE trial. This function calls it with the requested ROIs and
% reformats that sheet, rather than reimplementing the behavioural join.
%
% That join is not trivial and is the part worth not duplicating. Grid
% distance lives in subject_<id>_<cat>_swap_pairs.csv keyed by (Block,
% Trial); data_selection.csv supplies flip_time for the same keys; trials are
% matched to the imaging data on stimulus category and flip_time rather than
% on trial index, because retries share a trial_number and would otherwise
% pair with the wrong scan. Grid_Distance == 0 marks a retry or aborted swap
% and is dropped. Reproducing all of that here would be a second version to
% keep in step.
%
% The distance itself is the Manhattan distance between the two swapped items
% on the 2x5 grid of 0-indexed positions, as stored in swap_pairs.csv and
% verified against correct_position in 99.2% of 1584 swaps.
%
% -------------------------------------------------------------------------
% WHAT IS AND IS NOT IN THE OUTPUT
% -------------------------------------------------------------------------
% Columns: participant, roi, beta, distance, same_row.
%
% There is no run number, trial index or item name: the upstream script does
% not carry them into its Trials sheet, so they cannot be added here without
% changing it. If the analysis needs them, say so and they can be threaded
% through rather than re-derived by a second matching pass, which would risk
% disagreeing with the betas it is meant to describe.
%
% Trials are CORRECT update trials only, inherited from that script's
% correctOnly default. Pass 'correctOnly', false to include errors.
%
% OPTIONS
%   'rois'        ROIs to extract      (default {'Tail_L','Tail_R'})
%   'format'      'long' (default): one row per trial per ROI
%                 'wide': one row per trial, one column per ROI. Only
%                 possible when the ROIs share trials one-to-one; the
%                 function checks and refuses rather than silently
%                 misaligning them.
%   'outFile'     default derivatives/update_betas_distance/<name>.csv
%   'workDir'     where the upstream script writes its own output
%   'correctOnly','exclude','betaFiles','dropZeroDist','matchTol'
%                 passed straight through
%   'verbose'     default true
%
% Daniel Janko, 2026

%% ── Options ──────────────────────────────────────────────────────────────
p = inputParser;
p.KeepUnmatched = true;   % everything else is passed on to run_tail_distance_modulation
addRequired(p,  'bidsPath');
addParameter(p, 'rois',    {'Tail_L','Tail_R'}, @iscell);
addParameter(p, 'format',  'long', @(x) any(strcmpi(x,{'long','wide'})));
addParameter(p, 'outFile', '', @(x) ischar(x)||isstring(x));
addParameter(p, 'workDir', '', @(x) ischar(x)||isstring(x));
addParameter(p, 'verbose', true, @islogical);
parse(p, bidsPath, varargin{:});
opt = p.Results;
passThrough = namedargs_remaining(varargin, ...
    {'rois','format','outFile','workDir','verbose'});

bidsPath = char(opt.bidsPath);
workDir = char(opt.workDir);
if isempty(workDir)
    workDir = fullfile(bidsPath,'derivatives','update_betas_distance','_work');
end
if ~exist(workDir,'dir'); mkdir(workDir); end

outFile = char(opt.outFile);
if isempty(outFile)
    outFile = fullfile(bidsPath,'derivatives','update_betas_distance', ...
        sprintf('update_betas_distance_%s.csv', lower(opt.format)));
end
od = fileparts(outFile);
if ~isempty(od) && ~exist(od,'dir'); mkdir(od); end

if opt.verbose
    fprintf('\n=== UPDATE betas and swap distance ===\n');
    fprintf('ROIs   : %s\n', strjoin(opt.rois, ', '));
    fprintf('source : run_tail_distance_modulation, ''Trials'' sheet\n');
end

%% ── Run the upstream extraction ──────────────────────────────────────────
% Its own outputs go to workDir so this cannot overwrite an existing
% tail_distance_modulation analysis.
run_tail_distance_modulation(bidsPath, ...
    'rois', opt.rois, 'outputDir', workDir, passThrough{:});

xls = fullfile(workDir, 'tail_distance_modulation.xlsx');
if exist(xls,'file') ~= 2
    d = dir(fullfile(workDir,'tail_distance_modulation*.xlsx'));
    assert(~isempty(d), 'No tail_distance_modulation*.xlsx written to %s', workDir);
    xls = fullfile(d(1).folder, d(1).name);
end
D = readtable(xls, 'Sheet', 'Trials', 'TextType','char');

need = {'participant','roi','beta','distance'};
miss = need(~ismember(need, D.Properties.VariableNames));
assert(isempty(miss), 'Trials sheet is missing: %s', strjoin(miss,', '));

% The upstream script appends a synthetic bilateral mean as its own "ROI";
% keep it only if it was asked for.
keep = ismember(D.roi, opt.rois);
if any(~keep) && opt.verbose
    dropped = unique(D.roi(~keep));
    fprintf('dropping ROI(s) not requested: %s\n', strjoin(dropped', ', '));
end
D = D(keep, :);
assert(~isempty(D), 'No rows left for the requested ROIs.');

%% ── Reshape ──────────────────────────────────────────────────────────────
switch lower(opt.format)
    case 'long'
        T = D;
    case 'wide'
        % Wide needs the ROIs to describe the SAME trials in the same order.
        % Nothing in the Trials sheet identifies a trial, so the only safe
        % check is that every ROI contributes the same count per participant
        % and the same distance sequence. If they do not, the columns would
        % be silently misaligned and the file would be wrong in a way no one
        % would notice.
        rois = unique(D.roi, 'stable');
        subs = unique(D.participant, 'stable');
        T = table();
        for s = 1:numel(subs)
            sub = subs{s};
            sub1 = D(strcmp(D.participant, sub) & strcmp(D.roi, rois{1}), :);
            okSub = true;
            for r = 2:numel(rois)
                subR = D(strcmp(D.participant, sub) & strcmp(D.roi, rois{r}), :);
                if height(subR) ~= height(sub1) || ...
                        ~isequal(subR.distance, sub1.distance)
                    warning(['%s: ROIs do not describe the same trials ' ...
                        '(%s has %d rows, %s has %d). Excluded from the wide ' ...
                        'file; use format ''long''.'], sub, rois{1}, ...
                        height(sub1), rois{r}, height(subR));
                    okSub = false; break;
                end
            end
            if ~okSub; continue; end

            Tsub = sub1(:, {'participant','distance'});
            if ismember('same_row', D.Properties.VariableNames)
                Tsub.same_row = sub1.same_row;
            end
            for r = 1:numel(rois)
                subR = D(strcmp(D.participant, sub) & strcmp(D.roi, rois{r}), :);
                Tsub.(matlab.lang.makeValidName(rois{r})) = subR.beta;
            end
            T = [T; Tsub]; %#ok<AGROW>
        end
        assert(~isempty(T), ...
            ['No participant had matching trials across all ROIs. Use ' ...
             'format ''long''.']);
end

%% ── Report and write ─────────────────────────────────────────────────────
writetable(T, outFile);

if opt.verbose
    fprintf('\nrows            : %d\n', height(T));
    fprintf('participants    : %d\n', numel(unique(T.participant)));
    if strcmpi(opt.format,'long')
        fprintf('ROIs            : %s\n', strjoin(unique(T.roi,'stable')', ', '));
        for r = unique(T.roi,'stable')'
            m = strcmp(T.roi, r{1});
            fprintf('  %-14s %5d trials across %d participants\n', r{1}, ...
                sum(m), numel(unique(T.participant(m))));
        end
    end
    d = T.distance;
    fprintf('distance        : median %g, range %g-%g, %d distinct values\n', ...
        median(d,'omitnan'), min(d), max(d), numel(unique(d(~isnan(d)))));
    fprintf('trials per distance value:\n');
    u = unique(d(~isnan(d)))';
    for q = u
        fprintf('  %2g : %5d\n', q, sum(d == q));
    end
    fprintf('\nSaved: %s\n', outFile);
    fprintf(['Work files from the upstream script are in %s and can be ' ...
             'deleted.\n'], workDir);
end
end


%% =========================================================================
function rest = namedargs_remaining(args, drop)
% Return varargin minus the name-value pairs this function consumes, so the
% rest reach run_tail_distance_modulation unchanged.
rest = {}; k = 1;
while k < numel(args)
    nm = args{k};
    if (ischar(nm) || isstring(nm)) && any(strcmpi(char(nm), drop))
        k = k + 2; continue;
    end
    rest(end+1:end+2) = args(k:k+1); %#ok<AGROW>
    k = k + 2;
end
end

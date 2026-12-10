function T = mega_subject_report(outFile, bidsPath, included, skipped, reasons)
% MEGA_SUBJECT_REPORT  Write which participants entered an analysis, and why
% the others did not.
%
%   mega_subject_report(outFile, bidsPath, included, skipped, reasons)
%
% included  cellstr of subject labels that entered the analysis
% skipped   cellstr of subject labels that were skipped
% reasons   cellstr, same length as skipped, the reason for each
%
% Every participant listed in <bidsPath>/rawdata/participants.tsv gets one
% row. Participants that are neither in 'included' nor in 'skipped' are
% reported as skipped with reason 'no input data found'. Labels are compared
% with and without the 'sub-' prefix.
%
% Output: tab-separated file with columns participant, included, reason.
%
% Daniel Janko, 2026

if nargin < 4 || isempty(skipped); skipped = {}; end
if nargin < 5 || isempty(reasons); reasons = repmat({'skipped'}, size(skipped)); end
included = norm_labels(included);
skipped  = norm_labels(skipped);
reasons  = cellfun(@char, cellstr(reasons), 'UniformOutput', false);

allSubs = {};
try
    allSubs = mega_subjects(bidsPath);
catch
end
allSubs = unique([norm_labels(allSubs), included, skipped], 'stable');

n = numel(allSubs);
inc = zeros(n,1);
why = repmat({''}, n, 1);
for k = 1:n
    s = allSubs{k};
    if any(strcmp(included, s))
        inc(k) = 1;
    else
        j = find(strcmp(skipped, s), 1);
        if ~isempty(j) && j <= numel(reasons)
            why{k} = reasons{j};
        else
            why{k} = 'no input data found';
        end
    end
end
T = table(allSubs(:), inc, why, 'VariableNames', {'participant','included','reason'});

d = fileparts(outFile);
if ~isempty(d) && ~exist(d, 'dir'); mkdir(d); end
writetable(T, outFile, 'FileType', 'text', 'Delimiter', '\t');
fprintf('Subject report (%d of %d included): %s\n', sum(inc), n, outFile);
end

function c = norm_labels(c)
if isempty(c); c = {}; return; end
c = cellstr(c);
c = c(:)';
for k = 1:numel(c)
    if ~strncmp(c{k}, 'sub-', 4); c{k} = ['sub-' c{k}]; end
end
end

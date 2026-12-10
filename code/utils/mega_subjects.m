function [labels, ids] = mega_subjects(bidsPath)
% MEGA_SUBJECTS  Participant list from <bidsPath>/rawdata/participants.tsv.
%
%   [labels, ids] = mega_subjects(bidsPath)
%
% labels  {'sub-xq51', ...}   always with the 'sub-' prefix
% ids     {'xq51', ...}       always without it
%
% The first column of participants.tsv is used, whether or not it already
% carries the 'sub-' prefix. Empty rows are ignored. No exclusions are
% applied: every listed participant is returned, and each analysis decides
% per participant whether the data it needs are present.
%
% Daniel Janko, 2026

f = fullfile(char(bidsPath), 'rawdata', 'participants.tsv');
assert(exist(f, 'file') == 2, 'participants.tsv not found: %s', f);
txt = strsplit(fileread(f), {'\r\n', '\n'});
txt = txt(~cellfun(@(l) isempty(strtrim(l)), txt));
assert(numel(txt) >= 2, 'participants.tsv has no participants: %s', f);
ids = cell(1, numel(txt) - 1);
for k = 2:numel(txt)
    cols = strsplit(txt{k}, '\t');
    ids{k-1} = strtrim(cols{1});
end
ids = ids(~cellfun(@isempty, ids));
ids = regexprep(ids, '^sub-', '');
labels = strcat('sub-', ids);
end

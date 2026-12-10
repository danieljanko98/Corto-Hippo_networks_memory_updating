function tag = mega_folder_tag(pathTemplate)
% MEGA_FOLDER_TAG  Short name for a mask folder: its last path component
% that is not the SUB placeholder, made filesystem-safe. Identical to
% folder_tag() inside run_betaseries_roi_connectivity.m, so per-subject ROI
% beta files written by the pipeline (roi_singletrial_<tag>.mat) are the ones
% that analysis looks for.
%   .../masks/native/SUB/feedback/Update_gt_NoUpdate -> 'Update_gt_NoUpdate'
%   .../rois_coreg/SUB                               -> 'rois_coreg'
parts = strsplit(strrep(char(pathTemplate), '\', '/'), '/');
parts = parts(~cellfun(@isempty, parts));
parts = parts(~strcmp(parts, 'SUB'));
if isempty(parts); tag = 'masks'; else; tag = parts{end}; end
tag = regexprep(tag, '[^A-Za-z0-9_]', '_');
end

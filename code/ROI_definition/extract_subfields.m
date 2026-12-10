function extract_subfields(seg_path, out_dir)
% EXTRACT_SUBFIELDS  Binarise hippocampal subfield labels from ITK-SNAP segmentation.
%
% Usage:
%   extract_subfields('/data/.../layer_002.nii.gz', '/data/.../subfield_masks/sub-xx')

spm('defaults','fmri');

labels = [1  2  3  4  5  8  9   10   11  12 ...
          101 102 103 104 105 108 109 110 111 112];

rois   = {'CA1_L','CA2_L','DG_L','CA3_L','Tail_L','Sub_L','ErC_L','BA35_L','BA36_L','PhC_L', ...
          'CA1_R','CA2_R','DG_R','CA3_R','Tail_R','Sub_R','ErC_R','BA35_R','BA36_R','PhC_R'};

if ~exist(seg_path,'file')
    error('Segmentation not found: %s', seg_path);
end
if ~exist(out_dir,'dir'); mkdir(out_dir); end

fprintf('Loading: %s\n', seg_path);
V    = spm_vol(seg_path);
data = spm_read_vols(V);
fprintf('Shape: %dx%dx%d\n\n', size(data,1), size(data,2), size(data,3));

for i = 1:numel(labels)
    lbl  = labels(i);
    roi  = rois{i};
    mask = uint8(data == lbl);
    out  = fullfile(out_dir, [roi '_mask.nii']);

    Vout       = V;
    Vout.fname = out;
    Vout.dt    = [spm_type('uint8') 0];
    Vout.pinfo = [1; 0; 0];
    spm_write_vol(Vout, mask);
    fprintf('  label %3d  ->  %-10s  (%d voxels)\n', lbl, roi, sum(mask(:)));
end

fprintf('\nDone. Masks saved to: %s\n', out_dir);
end

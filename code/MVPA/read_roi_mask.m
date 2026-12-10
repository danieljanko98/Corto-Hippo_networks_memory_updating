function Y = read_roi_mask(fn)
% READ_ROI_MASK  Read a mask volume, SPM if available, niftiread otherwise.
%
% Both return the array in the file's own i,j,k order, so linear indices
% match maskLinIdx either way. The SPM fallback matters because
% run_RSA_models.slurm has #SPM_PATH commented out while still calling
% addpath on it.
Y = [];
if exist('spm_vol','file') == 2
    try
        Y = spm_read_vols(spm_vol(fn)); return;
    catch
    end
end
try
    Y = niftiread(fn);
catch ME
    warning('Could not read %s (%s)', fn, ME.message);
end
end

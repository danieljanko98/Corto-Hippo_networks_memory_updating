function normalise_parametric_contrasts(subNum, bidsPath, varargin)
% NORMALISE_PARAMETRIC_CONTRASTS  Warp parametric first-level contrasts to MNI.
%
% Thin wrapper around normalise_contrasts.m with the parametric GLM
% analysis types set as default.
%
% Usage:
%   normalise_parametric_contrasts(subNum, bidsPath)
%   normalise_parametric_contrasts(subNum, bidsPath, 'analysisTypes', {'pm_rt'})
%   normalise_parametric_contrasts(subNum, bidsPath, 'voxSize', [2 2 2])
%
% Inputs:
%   subNum   — subject number (integer) or label string (e.g. 'cp34')
%   bidsPath — BIDS root directory
%
% Optional name-value pairs:
%   'analysisTypes' : cell array of GLM subdirs to process
%                     Default: all parametric types listed below
%   'voxSize'       : output voxel size in mm   (default: [2 2 2])
%
% Output:
%   derivatives/firstlevelIndividual/<subLabel>/<aType>/wcon_XXXX.nii
%
% Daniel Janko, 2026

%% ── Parse inputs ─────────────────────────────────────────────────────────────
p = inputParser;
addRequired(p, 'subNum');
addRequired(p, 'bidsPath', @(x) ischar(x)||isstring(x));
addParameter(p, 'analysisTypes', {}, @iscell);
addParameter(p, 'voxSize', [2 2 2], @(x) isnumeric(x) && numel(x)==3);
parse(p, subNum, bidsPath, varargin{:});
opt = p.Results;

defaultTypes = {
    'pm_rt',
    'pm_dis',
    'pm_postswap',
    'pm_postswap_rt',
    'pm_simV1',
    'pm_simV2',
    'pm_simV4',
    'pm_simIT',
    'pm_surprise',
};

if isempty(opt.analysisTypes)
    analysisTypes = defaultTypes;
else
    analysisTypes = opt.analysisTypes;
end

%% ── Delegate to normalise_contrasts ─────────────────────────────────────────
normalise_contrasts(opt.subNum, char(opt.bidsPath), analysisTypes, opt.voxSize);

end

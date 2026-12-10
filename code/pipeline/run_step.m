function run_step(step, subj)
% RUN_STEP  Run one step of the MEGA pipeline with the settings in
%           config/mega_config.m.
%
%   run_step('glm_univariate', 3)        % participant 3 of participants.tsv
%   run_step('glm_univariate', 'xq51')   % or by ID
%   run_step('connectivity')             % group step
%   run_step('list')                     % print the steps in order
%
% Steps, in the order slurm/submit_all.sh runs them (S = per participant,
% G = group):
%   S preprocess          slice timing, motion estimation, mean functional
%   S coregister          T1w and functionals to the mean functional
%   S smooth              2 mm FWHM
%   S segment             six-tissue segmentation, c1-c3, forward deformation
%   S subfields           subfield masks from ITK-SNAP, coregistered to func
%   S trial_info          master trial list (roi_betas/<sub>/trial_info.mat)
%                         from the cleaned trial table, incl. swap labels
%   S glm_univariate      first-level cue and feedback GLMs
%   S glm_parametric      first-level parametric GLMs (+ pm_seltime)
%   S normalise_contrasts first-level contrasts -> MNI
%   G gm_mask             group grey-matter mask
%   G group_univariate    second level, univariate
%   G group_parametric    second level, parametric
%   G functional_rois     group clusters -> native ROIs (+ intersection)
%   G cluster_reports     FDR cluster tables for every second-level contrast
%   S lss_betas           LS-S single-trial betas, whole brain
%   S trial_betas_nii     single-trial beta images for The Decoding Toolbox
%   S lsa_betas           LS-A condition betas per ROI
%   S lss_roi_extract     LS-S betas averaged within every ROI
%   S mvpa_decode         baseline vs UPDATE decoding + DG permutation null
%   G group_mvpa          group decoding tests, permutation test
%   G group_roi_activation ROI activation t-tests
%   G distance_coding     beta ~ distance + update type
%   G connectivity        beta-series correlation
%   G plots               figures
%   G summary             pipeline_logs/pipeline_summary.tsv
%
% A step never throws. Each participant/step writes a status line
% (ok / skipped / failed / partial, with the reason) to
% derivatives/pipeline_logs/<step>/<sub>.tsv and its full console output to
% <sub>.log. A participant whose inputs for a step are missing is skipped
% for that step, not treated as an error, and later group steps report who
% entered them (subjects.tsv in each group output folder).
%
% Daniel Janko, 2026

if nargin < 1 || isempty(step); step = 'list'; end
if nargin < 2 || isempty(subj); subj = 0; end
step = char(step);

S = step_table();
if strcmpi(step, 'list')
    for k = 1:size(S,1)
        fprintf('%2d  %s  %s\n', k, ternary(S{k,2}, 'S', 'G'), S{k,1});
    end
    return;
end
k = find(strcmp(S(:,1), step), 1);
if isempty(k)
    fprintf(2, 'Unknown step ''%s''. run_step(''list'') shows the steps.\n', step);
    return;
end
perSubject = S{k,2};

cfg = mega_config();
setup_paths(cfg);
logDir = fullfile(cfg.logs, step);
if ~exist(logDir, 'dir'); mkdir(logDir); end

if perSubject
    [~, ids] = mega_subjects(cfg.root);
    if isnumeric(subj)
        if subj < 1 || subj > numel(ids)
            fprintf(2, 'Participant index %d out of range (1-%d).\n', subj, numel(ids));
            return;
        end
        id = ids{subj};
    else
        id = regexprep(char(subj), '^sub-', '');
    end
    label = ['sub-' id];
    tag = label;
else
    id = ''; label = ''; tag = '_group';
end

diaryFile = fullfile(logDir, [tag '.log']);
if exist(diaryFile, 'file'); delete(diaryFile); end
diary(diaryFile);
fprintf('=== %s | %s | %s ===\n', step, ternary(perSubject, label, 'group'), ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
t0 = tic;
status = 'ok'; msg = '';
try
    if perSubject
        missing = missing_inputs(step, cfg, label);
        if ~isempty(missing)
            status = 'skipped';
            msg = ['missing input: ' strjoin(missing, ' | ')];
            fprintf('SKIPPED: %s\n', msg);
        else
            problems = run_subject_step(step, cfg, id, label);
            if ~isempty(problems)
                status = 'partial'; msg = strjoin(problems, ' | ');
            end
        end
    else
        problems = run_group_step(step, cfg);
        if ~isempty(problems)
            status = 'partial'; msg = strjoin(problems, ' | ');
        end
    end
catch ME
    status = 'failed';
    msg = err_text(ME);
    fprintf(2, 'FAILED: %s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
end
secs = toc(t0);
fprintf('=== %s: %s (%.0f s) %s ===\n', step, upper(status), secs, msg);
diary off;
write_status(fullfile(logDir, [tag '.tsv']), step, ...
    ternary(perSubject, label, 'group'), status, msg, secs);
end


%% =========================================================================
function S = step_table()
% {name, perSubject}
S = { ...
    'preprocess',           true;
    'coregister',           true;
    'smooth',               true;
    'segment',              true;
    'subfields',            true;
    'trial_info',           true;
    'glm_univariate',       true;
    'glm_parametric',       true;
    'normalise_contrasts',  true;
    'gm_mask',              false;
    'group_univariate',     false;
    'group_parametric',     false;
    'functional_rois',      false;
    'cluster_reports',      false;
    'lss_betas',            true;
    'trial_betas_nii',      true;
    'lsa_betas',            true;
    'lss_roi_extract',      true;
    'mvpa_decode',          true;
    'group_mvpa',           false;
    'group_roi_activation', false;
    'distance_coding',      false;
    'connectivity',         false;
    'plots',                false;
    'summary',              false};
end


%% =========================================================================
function setup_paths(cfg)
addpath(genpath(cfg.code));
if exist(cfg.spm, 'dir'); addpath(cfg.spm); end
if exist(cfg.tdt, 'dir'); addpath(cfg.tdt); end
if ~exist('spm', 'file')
    error('SPM12 not found at %s (cfg.spm in mega_config.m).', cfg.spm);
end
spm('defaults', 'fmri');
spm_jobman('initcfg');
spm_get_defaults('cmdline', true);
end


%% =========================================================================
function missing = missing_inputs(step, cfg, label)
% Inputs a participant must have for a per-participant step. Anything
% missing -> the participant is skipped for this step with that reason.
raw  = fullfile(cfg.rawdata, label);
prep = fullfile(cfg.derivatives, 'preprocessing', label);
rb   = fullfile(cfg.derivatives, 'roi_betas', label);
roi  = strrep(cfg.subfields.coregDir, 'SUB', label);
trials = fullfile(cfg.trials, label, [label '_trials.tsv']);   % from clean_behavior.py
switch step
    case 'preprocess'
        need = {fullfile(raw, 'func', [label '_task-mega_run-*_bold.nii*'])};
    case 'coregister'
        need = {fullfile(prep, [label '_meanfunc.nii']), fullfile(prep, 'a*_bold.nii')};
    case 'smooth'
        need = {fullfile(prep, 'ra*_bold.nii')};
    case 'segment'
        need = {fullfile(prep, ['r' label '_T1w.nii'])};
    case 'subfields'
        need = {fullfile(raw, 'anat', cfg.subfields.segPattern), ...
                fullfile(raw, 'anat', [label '_T2w.nii']), ...
                fullfile(prep, ['r' label '_T1w.nii'])};
    case 'trial_info'
        need = {fullfile(prep, 'ra*_bold.nii'), trials};
    case 'glm_univariate'
        need = {fullfile(prep, 'sra*_bold.nii'), fullfile(prep, 'rp_a*_bold.txt'), trials, ...
                fullfile(prep, 'c1*.nii'), fullfile(prep, 'c2*.nii'), fullfile(prep, 'c3*.nii')};
    case 'glm_parametric'
        need = {fullfile(prep, 'sra*_bold.nii'), fullfile(prep, 'rp_a*_bold.txt'), trials};
    case 'normalise_contrasts'
        need = {fullfile(prep, ['y_r' label '_T1w.nii'])};
    case 'lss_betas'
        need = {fullfile(rb, 'trial_info.mat'), fullfile(prep, 'c1*.nii'), ...
                fullfile(prep, 'ra*_bold.nii')};
    case 'trial_betas_nii'
        need = {fullfile(rb, 'wholebrain_betas.mat')};
    case 'lsa_betas'
        need = {fullfile(rb, 'trial_info.mat'), fullfile(roi, '*_mask.nii')};
    case 'lss_roi_extract'
        need = {fullfile(rb, 'wholebrain_betas.mat')};
    case 'mvpa_decode'
        need = {fullfile(rb, 'wholebrain_betas.mat'), fullfile(roi, '*_mask.nii'), ...
                fullfile(cfg.derivatives, 'trial_betas', label, 'trial_metadata.mat')};
    otherwise
        need = {};
end
missing = {};
for k = 1:numel(need)
    if isempty(dir(need{k})); missing{end+1} = need{k}; end %#ok<AGROW>
end
end


%% =========================================================================
function problems = run_subject_step(step, cfg, id, label)
root = cfg.root;
ow   = cfg.overwrite;
prep = fullfile(cfg.derivatives, 'preprocessing', label);
problems = {};
switch step
    case 'preprocess'
        preprocess_fmri(id, root);

    case 'coregister'
        coregister_to_meanfunc(id, root);

    case 'smooth'
        smooth_individual(id, root);

    case 'segment'
        segment_t1w(id, root, 'overwrite', ow);
        % The explicit first-level brain mask is built from c1-c3; rebuild it
        % from this segmentation.
        bm = fullfile(prep, 'brainmask_epi.nii');
        if ow && exist(bm, 'file'); delete(bm); end

    case 'subfields'
        hits = dir(fullfile(cfg.rawdata, label, 'anat', cfg.subfields.segPattern));
        seg  = fullfile(hits(1).folder, hits(1).name);
        if numel(hits) > 1
            fprintf('Several segmentations match; using %s\n', hits(1).name);
        end
        tmp = '';
        if endsWith(seg, '.gz')
            tmp = tempname; mkdir(tmp);
            seg = char(gunzip(seg, tmp));
        end
        maskDir = strrep(cfg.subfields.maskDir, 'SUB', label);
        extract_subfields(seg, maskDir);
        if ~isempty(tmp); rmdir(tmp, 's'); end
        coregister_rois_v3(id, root, 'roiDir', cfg.subfields.maskDir, 'overwrite', true);

    case 'trial_info'
        extract_roi_betas_fast(id, root, 'trialInfoOnly', true);

    case 'glm_univariate'
        for t = cfg.univariate.types
            problems = attempt(problems, t{1}, @() glm_firstlevel_univariate_train(id, root, t{1}));
        end

    case 'glm_parametric'
        for t = cfg.parametric.types
            problems = attempt(problems, t{1}, @() glm_firstlevel_parametric(id, root, t{1}));
        end
        problems = attempt(problems, cfg.parametric.seltime, @() glm_firstlevel_pm_seltime(id, root));

    case 'normalise_contrasts'
        types = [cfg.univariate.types, cfg.parametric.types, {cfg.parametric.seltime}];
        normalise_contrasts(id, root, types, cfg.normalise.voxSize);

    case 'lss_betas'
        extract_wholebrain_betas(id, root, [], 'overwrite', ow);

    case 'trial_betas_nii'
        write_trial_betas_nii(id, root, 'overwrite', ow);

    case 'lsa_betas'
        extract_roi_betas_lsa(id, root, 'roiDirs', cfg.roiActivation.roiDirs);

    case 'lss_roi_extract'
        dirs = unique([{cfg.subfields.coregDir}, cfg.connectivity.maskDirs], 'stable');
        for k = 1:numel(dirs)
            d    = dirs{k};
            tag  = mega_folder_tag(d);
            here = strrep(d, 'SUB', label);
            if isempty(dir(fullfile(here, '*.nii')))
                problems{end+1} = sprintf('%s: no masks in %s', tag, here); %#ok<AGROW>
                continue;
            end
            problems = attempt(problems, tag, @() extract_roi_betas_from_wholebrain(root, ...
                'maskDir', d, 'outFile', ['roi_singletrial_' tag '.mat'], ...
                'subjects', {label}, 'overwrite', true));
        end

    case 'mvpa_decode'
        problems = attempt(problems, 'tdt_roi_baseline_vs_swap', ...
            @() tdt_roi_baseline_vs_swap(id, root));
        problems = attempt(problems, 'roi_decoding_permutation', ...
            @() roi_decoding_permutation(id, root, 'rois', cfg.mvpa.permRois, ...
                'nPerm', cfg.mvpa.nPerm, 'maskDir', cfg.subfields.coregDir));
end
end


%% =========================================================================
function problems = run_group_step(step, cfg)
root = cfg.root;
der  = cfg.derivatives;
labels = mega_subjects(root);
problems = {};
switch step
    case 'gm_mask'
        maskPath = fullfile(der, 'secondlevelFinal', 'masks', ...
            sprintf('group_gm_mask_thr%02d.nii', round(cfg.gmMask.threshold * 100)));
        if cfg.overwrite
            if exist(maskPath, 'file'); delete(maskPath); end
            for s = 1:numel(labels)
                old = dir(fullfile(der, 'preprocessing', labels{s}, 'wc1*.nii'));
                for k = 1:numel(old); delete(fullfile(old(k).folder, old(k).name)); end
            end
        end
        make_group_gm_mask(root, cfg.gmMask.threshold, cfg.gmMask.voxSize);

    case 'group_univariate'
        for t = cfg.univariate.types
            problems = attempt(problems, t{1}, @() glm_secondlevel_univariate(root, t{1}));
        end

    case 'group_parametric'
        for t = cfg.parametric.types
            problems = attempt(problems, t{1}, @() glm_secondlevel_parametric(root, t{1}));
        end
        problems = attempt(problems, cfg.parametric.seltime, @() glm_secondlevel_pm_seltime(root));

    case 'functional_rois'
        c   = cfg.clusters;
        thr = {'pCFT', c.pCFT, 'clusterCorr', c.clusterCorr, ...
               'clusterAlpha', c.clusterAlpha, 'minClusterK', c.minClusterK};
        glm = cfg.froi.glm;
        for k = 1:numel(cfg.froi.contrasts)
            con = cfg.froi.contrasts{k};
            archive_previous(fullfile(der, 'masks', 'MNI', glm, con), {}, cfg.overwrite);
            archive_previous(fullfile(der, 'masks', 'native', 'SUB', glm, con), labels, cfg.overwrite);
            problems = attempt(problems, con, @() create_peak_masks(root, glm, {con}, ...
                fullfile(der, 'secondlevelFinal', glm, con), thr{:}, ...
                'defPattern', cfg.deformPattern, 'subIDs', labels));
        end
        I = cfg.froi.intersection;
        outMNI = fullfile(der, 'masks', I.name);
        archive_previous(outMNI, {}, cfg.overwrite);
        archive_previous(fullfile(der, 'masks', 'native', 'SUB', I.name), labels, cfg.overwrite);
        problems = attempt(problems, I.name, @() make_intersection_mask( ...
            fullfile(der, 'masks', 'MNI', glm, I.A), fullfile(der, 'masks', 'MNI', glm, I.B), ...
            cfg.rawdata, outMNI, root, ...
            'maskApattern', 'all_clusters_MNI.nii', 'maskBpattern', 'all_clusters_MNI.nii', ...
            'deformGlob', cfg.deformPattern, 'outSubdir', I.name, ...
            'minVoxels', I.minVoxels, 'subjects', labels));

    case 'cluster_reports'
        % Every second-level contrast: clusters at voxel p < pCFT and
        % cluster-level FDR (Methods), written to <contrast>/clusters_FDR/.
        c = cfg.clusters;
        types = [cfg.univariate.types, cfg.parametric.types, {cfg.parametric.seltime}];
        for t = types
            hits = dir(fullfile(der, 'secondlevelFinal', t{1}, '*', 'SPM.mat'));
            for h = 1:numel(hits)
                [~, con] = fileparts(hits(h).folder);
                outD = fullfile(hits(h).folder, 'clusters_FDR');
                archive_previous(outD, {}, true);
                problems = attempt(problems, [t{1} '/' con], @() create_peak_masks( ...
                    root, t{1}, {con}, hits(h).folder, ...
                    'pCFT', c.pCFT, 'clusterCorr', c.clusterCorr, ...
                    'clusterAlpha', c.clusterAlpha, 'minClusterK', c.minClusterK, ...
                    'warp', false, 'mniOutDir', outD, 'subIDs', labels));
            end
        end

    case 'group_mvpa'
        problems = attempt(problems, 'tdt_roi_swap3_group', ...
            @() tdt_roi_swap3_group(root, cfg.mvpa.outputDir, cfg.mvpa.tdtPrefix));
        report_by_glob(fullfile(cfg.mvpa.outputDir, 'subjects_decoding.tsv'), root, labels, ...
            fullfile(der, 'searchlight', 'SUB', [cfg.mvpa.tdtPrefix '*']), ...
            'no decoding results (mvpa_decode skipped or failed)');
        problems = attempt(problems, 'roi_decoding_permutation_group', ...
            @() roi_decoding_permutation_group(root, 'nGroupPerm', cfg.mvpa.nGroupPerm));
        report_by_glob(fullfile(der, 'roi_decoding_perm', 'subjects.tsv'), root, labels, ...
            fullfile(der, 'roi_decoding_perm', 'SUB', '*.mat'), ...
            'no permutation results (mvpa_decode skipped or failed)');

    case 'group_roi_activation'
        run_hippo_activation_group_train(root, cfg.roiActivation.outputDir, cfg.roiActivation.rois);

    case 'distance_coding'
        export_update_betas_distance(root, 'rois', cfg.distance.rois, ...
            'workDir', cfg.distance.outputDir, ...
            'betaFiles', {'roi_singletrial_rois_coreg.mat'});

    case 'connectivity'
        run_betaseries_roi_connectivity(root, ...
            'maskDirs',       cfg.connectivity.maskDirs, ...
            'prefixRoiNames', true, ...
            'roiExclude',     cfg.connectivity.roiExclude, ...
            'globalDemean',   cfg.connectivity.globalDemean, ...
            'outputDir',      cfg.connectivity.outputDir);

    case 'plots'
        problems = make_plots(cfg, labels);

    case 'summary'
        pipeline_summary(cfg);
end
end


%% =========================================================================
function problems = make_plots(cfg, labels)
root = cfg.root;
der  = cfg.derivatives;
P    = cfg.plots;
problems = {};

% Beta-series pairs. Values come from the main analysis workbook, so every
% figure shows the values that were tested.
res   = fullfile(cfg.connectivity.outputDir, 'betaseries_roi_connectivity.xlsx');
modes = {P.connectivity.mode};
if strcmpi(P.connectivity.mode, 'both'); modes = {'auto', 'list'}; end
for m = modes
    problems = attempt(problems, ['connectivity pairs (' m{1} ')'], ...
        @() run_betaseries_pair_batch(root, 'mode', m{1}, 'resultsFile', res, ...
            'listFile', P.connectivity.listFile, 'selectBy', P.connectivity.selectBy, ...
            'alpha', P.connectivity.alpha, 'maskDirs', cfg.connectivity.maskDirs, ...
            'prefixRoiNames', true, 'roiExclude', cfg.connectivity.roiExclude));
end

% Distance coding
problems = attempt(problems, 'distance coding', ...
    @() plot_tail_distance_slopes(cfg.distance.outputDir, P.distance{:}));

% Parametric slopes within each contrast's own group clusters
c = cfg.clusters;
for k = 1:size(P.pmod, 1)
    a = P.pmod{k,1}; con = P.pmod{k,2};
    grp = fullfile(der, 'secondlevelFinal', a, con);
    nat = fullfile(der, 'masks', 'native', 'SUB', a, con);
    if exist(fullfile(grp, 'SPM.mat'), 'file') ~= 2
        problems{end+1} = sprintf('pmod %s/%s: no group SPM.mat', a, con); %#ok<AGROW>
        continue;
    end
    archive_previous(fullfile(der, 'masks', 'MNI', a, con), {}, cfg.overwrite);
    archive_previous(nat, labels, cfg.overwrite);
    problems = attempt(problems, sprintf('pmod ROIs %s/%s', a, con), @() create_peak_masks( ...
        root, a, {con}, grp, 'pCFT', c.pCFT, 'clusterCorr', c.clusterCorr, ...
        'clusterAlpha', c.clusterAlpha, 'minClusterK', c.minClusterK, ...
        'defPattern', cfg.deformPattern, 'subIDs', labels));
    if isempty(dir(fullfile(der, 'masks', 'MNI', a, con, 'cluster_*.nii')))
        fprintf('pmod %s/%s: no surviving cluster - no figure.\n', a, con);
        continue;
    end
    problems = attempt(problems, sprintf('pmod figure %s/%s', a, con), ...
        @() plot_pmod_roi_slopes(root, 'analysis', a, 'contrast', con, ...
            'maskDir', nat, 'roiSource', 'dependent', ...
            'outputDir', fullfile(der, 'figures', 'pmod_slopes', a)));
end
end


%% =========================================================================
function problems = attempt(problems, name, fn)
% Run one sub-analysis; a failure is recorded and the step goes on.
try
    fn();
catch ME
    fprintf(2, '\n*** %s FAILED: %s\n', name, getReport(ME, 'extended', 'hyperlinks', 'off'));
    problems{end+1} = sprintf('%s failed: %s', name, err_text(ME));
end
end


function archive_previous(d, labels, doIt)
% Move earlier output out of the way so stale masks or tables from an older
% run are never picked up: everything in d goes to d/_previous_<timestamp>/.
% A SUB placeholder is expanded for every participant.
if ~doIt; return; end
if contains(d, 'SUB')
    for s = 1:numel(labels); archive_previous(strrep(d, 'SUB', labels{s}), {}, true); end
    return;
end
if ~exist(d, 'dir'); return; end
items = dir(d);
items = items(~ismember({items.name}, {'.', '..'}) & ~startsWith({items.name}, '_previous_'));
if isempty(items); return; end
dest = fullfile(d, ['_previous_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))]);
mkdir(dest);
for k = 1:numel(items)
    movefile(fullfile(d, items(k).name), dest);
end
fprintf('Earlier output moved to %s\n', dest);
end


function report_by_glob(outFile, root, labels, pattern, reason)
ok = {}; bad = {};
for s = 1:numel(labels)
    if isempty(dir(strrep(pattern, 'SUB', labels{s})))
        bad{end+1} = labels{s}; %#ok<AGROW>
    else
        ok{end+1} = labels{s}; %#ok<AGROW>
    end
end
mega_subject_report(outFile, root, ok, bad, repmat({reason}, size(bad)));
end


function write_status(f, step, who, status, msg, secs)
fid = fopen(f, 'w');
if fid < 0; return; end
fprintf(fid, 'step\tparticipant\tstatus\tmessage\tseconds\tfinished\n');
fprintf(fid, '%s\t%s\t%s\t%s\t%.0f\t%s\n', step, who, status, ...
    regexprep(msg, '[\t\r\n]+', ' '), secs, ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
fclose(fid);
end


function s = err_text(ME)
s = ME.message;
if ~isempty(ME.stack)
    s = sprintf('%s (%s line %d)', s, ME.stack(1).name, ME.stack(1).line);
end
s = regexprep(s, '[\t\r\n]+', ' ');
end


function o = ternary(c, a, b)
if c; o = a; else; o = b; end
end

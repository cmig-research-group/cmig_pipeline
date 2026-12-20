function dof = get_dof_tfmri_bids(func_dir, tasknames)
% GET_DOF_TFMRI_BIDS  Per-run tfMRI degrees of freedom from the NIfTI pipeline; NIfTI version of get_dof_tfmri.
%   dof = get_dof_tfmri_bids(func_dir, tasknames)
%   func_dir: session func/ folder of the func analysis; tasknames: e.g. {'MID','SST','nBack'}
%   dof.(TASK).r0N for each BIDS run N with betas, as get_dof_tfmri, and dof.(TASK).all for the
%   concatenated runs; NaN when motionqc.tsv has no value
%   motionqc.tsv numbers its per-run columns by position among the analysed runs (r01 =
%   first analysed run), not by BIDS run, so the k-th run with betas takes column r0k.
dof = struct();
for k = 1:numel(tasknames)
    t = lower(tasknames{k});
    flist = dir(fullfile(func_dir, sprintf('*_task-%s_run-*_desc-*_beta.nii.gz', t)));
    if isempty(flist)   % func analysis names before cmig_pipeline_dev 95cc416
        flist = dir(fullfile(func_dir, sprintf('*_task-%s_cond-*_run-*_beta.nii.gz', t)));
    end
    runs = unique(regexprep({flist.name}, '.*_run-(\d+)_.*', '$1'));
    if isempty(runs), continue; end
    tbl = [];
    fname = TractQuant_bids_file(func_dir, sprintf('*_task-%s_motionqc.tsv', t), false);
    if ~isempty(fname)
        tbl = readtable(fname, 'FileType', 'text', 'Delimiter', '\t', 'VariableNamingRule', 'preserve');
    end
    for r = 1:numel(runs)
        col = sprintf('mr_y_qc__mot__tfmri__%s__r%02d_dof', t, r);
        dof_tmp = NaN;
        if ~isempty(tbl) && ismember(col, tbl.Properties.VariableNames)
            dof_tmp = tbl.(col)(1);
        else
            fprintf('WARNING: no %s in %s\n', col, func_dir);
        end
        dof.(tasknames{k}).(['r0' num2str(str2double(runs{r}))]) = dof_tmp;   % same field names as get_dof_tfmri
    end
    % concatenated runs
    col = sprintf('mr_y_qc__mot__tfmri__%s_dof', t);
    dof.(tasknames{k}).all = NaN;
    if ~isempty(tbl) && ismember(col, tbl.Properties.VariableNames)
        dof.(tasknames{k}).all = tbl.(col)(1);
    end
end
end

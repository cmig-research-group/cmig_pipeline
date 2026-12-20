function applyTractQuant_dwi(dirname_dwi, dirname_tractquant, dirname_atlas, dirname_out, varargin)
    % get constrasts and conditions
    p = inputParser;
    addParameter(p, 'orient', 'RAS');
    addParameter(p, 'atlas_id', 'ABCD3_cor10');
    addParameter(p, 'interp', 1); % nearest=0; linear=1; cubic=2; 
    addParameter(p, 'force', true);
    % 'bids' = <root>/sub-XXXXXXXX/ses-YYY; 'mmps' = <root>/DTIREG_<subjname>.
    addParameter(p, 'output_org', 'bids', @(x) ismember(x, {'mmps', 'bids'}));
    addParameter(p, 'save_mat', true);   % write DT_reg_<atlas_id>_dwi.mat (reg, af, rb)
    addParameter(p, 'save_vars', []);  % write dwi/<sub>_<ses>_atlas-<label>_{dwi,qmat,bvals}.mat, reg space only (output_org 'bids'); default: NIfTI inputs only

    parse(p, varargin{:})
    orient = p.Results.orient;
    atlas_id = p.Results.atlas_id;
    interp = p.Results.interp;
    force = p.Results.force;
    output_org = p.Results.output_org;
    save_mat = p.Results.save_mat;
    save_vars = p.Results.save_vars;
    atlas_label = lower(strtok(atlas_id, '_')); % atlas entity of the per-variable file names

    % NIfTI inputs when dirname_dwi is <abcd_preproc root>/sub-X/ses-Y; MMPS inputs when it is a DTIPROC container
    dirname_dwi = regexprep(dirname_dwi, '[\\/]+$', '');
    [parent, ses] = fileparts(dirname_dwi);
    [~, sub] = fileparts(parent);
    bids_input = startsWith(sub, 'sub-') && startsWith(ses, 'ses-');
    if isempty(save_vars), save_vars = bids_input; end
    save_vars = save_vars && strcmp(output_org, 'bids');
    if bids_input && ~strcmp(output_org, 'bids')
        error('NIfTI inputs need output_org=''bids''');
    end

    % sub and ses ids, output directory info 
    if ~bids_input
        [~, dirname, ext] = fileparts(dirname_dwi);
        dirname = [dirname, ext];
        parts     = strsplit(dirname, '_');
        sub = map_participant_id(parts{3});
        ses  = map_session_id(parts{4});
    end
    if strcmp(output_org, 'bids')
        dirname_outreg = fullfile(dirname_out, sub, ses);
    else
        dirname_outreg = fullfile(dirname_out, strrep(dirname, 'DTIPROC', 'DTIREG'));
    end
    fname_out = fullfile(dirname_outreg, ['DT_reg_', atlas_id, '_dwi.mat']);
    fname_var = @(name) fullfile(dirname_outreg, 'dwi', sprintf('%s_%s_atlas-%s_%s.mat', sub, ses, atlas_label, name));

    % skip subjects that already have complete outputs unless forced (bvals is written last)
    fname_out_check = dir(fname_out);
    mat_done = ~save_mat || (~isempty(fname_out_check) && fname_out_check.bytes > 0);
    vars_done = ~save_vars || exist(fname_var('bvals'), 'file');
    if ~force && mat_done && vars_done
        fprintf('%s exists. Moving on\n', fname_out);
        return
    end
    % force overwrites file by file: bvals (written last) goes first, so an interrupted run is not taken as complete
    if force && save_vars && exist(fname_var('bvals'), 'file')
        delete(fname_var('bvals'));
    end

    % load the DWI data
    tLoadDWIinit = tic;
    fprintf('Loading DWI data from %s\n', dirname_dwi);
    if bids_input
        [vol, M_vol, qmat, bvals] = load_dwi_bids(fullfile(dirname_dwi, 'dwi'));
    else
        parms = [];
        parms.flex_flag = 1;
        parms.infix = 'corr_regT1_wmbc';
        args = mmil_parms2args(parms);
        [vol, M_vol, qmat, bvals] = DTI_MMIL_Load_Data(dirname_dwi, args{:});
    end
    tLoadDWI = toc(tLoadDWIinit);
    fprintf('Loaded DWI data in %f seconds\n', tLoadDWI);

    % apply the tractquant warps to the DWI data
    tApplyTQinit = tic;
    if strcmp(output_org, 'bids')
        dirname_tq = fullfile(dirname_tractquant, sub, ses);
    else
        dirname_tq = fullfile(dirname_tractquant, strrep(dirname, 'DTIPROC', 'DTIREG'));
    end
    fprintf('Applying TractQuant warps to DWI data from %s\n', dirname_tq);
    % the .mat only when missing or forced (af and rb spaces are for it alone)
    write_mat = save_mat && (force || ~mat_done);
    if write_mat
        [vol_DWI_reg, vol_DWI_af, vol_DWI_rb] = applyTractQuant_vol(vol, M_vol, dirname_tq, ...
            dirname_atlas, 'orient', orient, 'atlas_id', atlas_id, 'interp', interp);
    else
        vol_DWI_reg = applyTractQuant_vol(vol, M_vol, dirname_tq, ...
            dirname_atlas, 'orient', orient, 'atlas_id', atlas_id, 'interp', interp);
    end
    tApplyTQ = toc(tApplyTQinit);
    fprintf('Applied TractQuant warps in %f seconds\n', tApplyTQ);
    
    % save the registered DWI data
    tSaveDWIinit = tic;
    if ~exist(dirname_outreg, 'dir')
        mkdir(dirname_outreg);
    end
    if write_mat
        fprintf('Saving registered DWI data to %s\n', fname_out);
        save(fname_out, 'vol_DWI_reg', 'vol_DWI_af', 'vol_DWI_rb', 'qmat', 'bvals', '-v7.3');
    end
    if save_vars % full grid, reg space
        reg_write_var(fname_var('dwi'), struct('measmat', single(vol_DWI_reg)), force);
        reg_write_var(fname_var('qmat'), struct('measmat', qmat), force);
        reg_write_var(fname_var('bvals'), struct('measmat', bvals), force);
        fprintf('Saved registered DWI data to %s\n', fileparts(fname_var('dwi')));
    end
    tSaveDWI = toc(tSaveDWIinit);
    fprintf('Saved registered DWI data in %f seconds\n', tSaveDWI);
end

function [vol, M_vol, qmat, bvals] = load_dwi_bids(dwi_dir)
% Load the one *_run-*_dwi.nii.gz in dwi_dir with its .bval/.bvec; qmat in RAS world,
% converted as in the analysis stream (cmig_analyze_bids_dwi.m load_dwi_data).
    flist = dir(fullfile(dwi_dir, '*_run-*_dwi.nii.gz'));
    if numel(flist) ~= 1
        error('Expected one *_run-*_dwi.nii.gz in %s, found %d', dwi_dir, numel(flist));
    end
    fname_dwi = fullfile(flist.folder, flist.name);
    [vol, M_vol] = niftiread_amd(fname_dwi);
    vol = double(vol);
    bvec = load(strrep(fname_dwi, '.nii.gz', '.bvec'));
    if size(bvec,1) ~= 3, bvec = bvec'; end
    bvals = load(strrep(fname_dwi, '.nii.gz', '.bval'));
    bvals = bvals(:);
    % bvecs are relative to the image axes, x negated when the affine's 3x3 has a
    % positive determinant (BIDS/FSL)
    R = M_vol(1:3,1:3);
    R = bsxfun(@rdivide, R, sqrt(sum(R.^2,1)));
    if det(R) > 0, bvec(1,:) = -bvec(1,:); end
    qmat = (R*bvec)';
end

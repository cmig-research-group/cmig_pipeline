function [errs, reg_new, written] = TractQuant_reg(datadir, dirname, dirname_reg, dirname_atlas, atlas_id, force, dirname_fs, varargin)
% TRACTQUANT_REG  Register one session to a TractQuant atlas and write the registered outputs.
%   [errs, reg_new, written] = TractQuant_reg(datadir, dirname, dirname_reg, dirname_atlas, atlas_id, force, dirname_fs, ...)
%   The outputs are written in blocks, each in its own try: warp, anat, dwi (with synth nu), surf,
%   fiber, aseg, aparcaseg. A block is complete when the last file it writes exists (the dwi block's
%   synthesized nu, in anat/, too). A rerun reuses the saved warp (warp/: the transforms and the double
%   forward warp; the reverse warp is recomputed from it) when the warp block is complete, its fields are
%   double and its mask checksum is the atlas's, and writes only the incomplete blocks. Otherwise it
%   registers anew and rewrites every block, so all outputs come from one warp.
%   reg_new: true when a new registration was computed (the tfMRI and DWI-series warps are then stale).
%   written: per block, whether it ran (wrote its outputs or failed trying); all false with nothing to do.
%   errs: the registration's error (reg; the blocks then fail with it), each block's, and labels_mat,
%   tfmri, dwiseries ('' when it succeeded or had nothing to do); notrun: a block not run because its
%   input does not exist (not an error). Called without an output, the first error is rethrown after
%   the other blocks ran.

% TO DO: 
% add better check on what files/directories exist/missing 

% parse options
p = inputParser;
addParameter(p, 'smfacts1', [16 8 3]);
addParameter(p, 'lambdas0', 1);
addParameter(p, 'lambdas1', 0);
addParameter(p, 'lambdas2', [1e0 3e-1 3e-1]);
addParameter(p, 'channels', 'all'); % 'all' uses T1, wm, gm_new, and vol_MF(:,:,:,[1 2:6 16 31]),
                                    % 'struct' uses only T1, wm, gm_new
                                    % to specify individual diffusion channels provide list of 
                                    % vol_MF indices to include.
                                    % specify as array: {,'mf1' 'mf2' 'mf3' ....}
                                    % T1, wm and gm_new are always used.
addParameter(p, 'dirname_fsico', '');
addParameter(p, 'dirname_swi', '');
addParameter(p, 'subjid', '');
addParameter(p, 'outfiles', 'all'); % which files to save (and therefore which modalities to warp
                                    % 'all'
                                    % 'min' : DT_reg_{atlas_id}.mat and  DT_reg_{atlas_id}_corr.mat
                                    % 'rsi' : 'min' plus DT_reg_{atlas_id}_rsi.mat
                                    % 'ico' : 'min' plus DT_reg_{atlas_id}_ico.mat
                                    % 'synth' :  'min' plus DT_reg_{atlas_id}_synth.mat
                                    % 'labels' :  'min' plus DT_reg_{atlas_id}_labels.mat
addParameter(p, 'rescaling_dMRI', false); % rescale dMRI data
addParameter(p, 'plotflag', false);
addParameter(p, 'labellist_wm', [2 7 10 16 28 31 41 44 46 49 60 62 63 77 80 85 254 3000:5002]);
addParameter(p, 'labellist_gm', [8 47 1000:2999]); % Include Cerebellar GM
addParameter(p, 'labellist_lv', [4 43 31 63]); % Include choroid plexus
addParameter(p, 'sexilist', [1 2]);
addParameter(p, 'ssflag', false, @(x) islogical(x) || isnumeric(x));
addParameter(p, 'age', [], @(x) isnumeric(x) || isempty(x));
addParameter(p, 'output_org', 'bids', @(x) ismember(x, {'mmps', 'bids'})); % 'bids': sub-X/ses-Y; 'mmps': DTIREG_*
addParameter(p, 'anat_proc_dir', '');     % NIfTI inputs: root of <sub>/<ses>/anat with the processed T1w, T2w (rec-norm where there is one)
addParameter(p, 'anat_analysis_dir', ''); % NIfTI inputs: root of <sub>/<ses>/anat with the ico5 surfaces
addParameter(p, 'SH_order_rsi', [4 4 0]); % SH order per RSI compartment, MMPS inputs; NIfTI inputs take it from the rsicoef sidecar
addParameter(p, 'compname_rsi', {'res' 'hin' 'free'}); % RSI compartment names for calcRSI, one per SH_order_rsi entry
addParameter(p, 'save_mat', true);    % write the DT_reg_<atlas_id>*.mat files
addParameter(p, 'save_vars', []);     % write one MAT v7.3 file per variable in <modality>/ (output_org 'bids' only); default: NIfTI inputs only
addParameter(p, 'tfmri_flag', true);  % run applyTractQuant_tfmri after registration; skipped without dirname_fmri
addParameter(p, 'dirname_fmri', '');  % applyTractQuant_tfmri dirname_fmri
addParameter(p, 'tfmri_opts', {});    % further name/value options for applyTractQuant_tfmri
addParameter(p, 'dwi_flag', false);   % run applyTractQuant_dwi last; skipped without dirname_dwi
addParameter(p, 'dirname_dwi', '');   % applyTractQuant_dwi dirname_dwi
addParameter(p, 'dwi_opts', {});      % further name/value options for applyTractQuant_dwi

parse(p, varargin{:})
smfacts1 = p.Results.smfacts1;
lambdas0 = p.Results.lambdas0;
lambdas1 = p.Results.lambdas1;
lambdas2 = p.Results.lambdas2;
channels = p.Results.channels;
dirname_fsico = p.Results.dirname_fsico;
dirname_swi = p.Results.dirname_swi;
subjid = p.Results.subjid;
outfiles = p.Results.outfiles;
rescaling_dMRI = p.Results.rescaling_dMRI;
sexilist = p.Results.sexilist;
ssflag = p.Results.ssflag;
age = p.Results.age;
labellist_wm = p.Results.labellist_wm;
labellist_gm = p.Results.labellist_gm;
labellist_lv = p.Results.labellist_lv;
plotflag = p.Results.plotflag;
output_org = p.Results.output_org;
anat_proc_dir = p.Results.anat_proc_dir;
anat_analysis_dir = p.Results.anat_analysis_dir;
SH_order_rsi = p.Results.SH_order_rsi;
compname_rsi = p.Results.compname_rsi;
if numel(SH_order_rsi) ~= numel(compname_rsi)
    error('SH_order_rsi has %d compartments, compname_rsi %d names', numel(SH_order_rsi), numel(compname_rsi));
end
save_mat = p.Results.save_mat;
save_vars = p.Results.save_vars;
tfmri_flag = p.Results.tfmri_flag;
dirname_fmri = p.Results.dirname_fmri;
tfmri_opts = p.Results.tfmri_opts;
dwi_flag = p.Results.dwi_flag;
dirname_dwi = p.Results.dirname_dwi;
dwi_opts = p.Results.dwi_opts;

tOverall = tic;
fprintf(1,'***Start*** interactive=%d now=%s\n', isinteractive, datestr(now));

% NIfTI inputs when dirname is sub-X/ses-Y; MMPS inputs when it is a DTIPROC container
bids_input = startsWith(dirname, 'sub-');
if isempty(save_vars), save_vars = bids_input; end
if bids_input
    if ~strcmp(output_org, 'bids') || ssflag
        error('NIfTI inputs need output_org=''bids'' and ssflag=false');
    end
    parts = strsplit(dirname, '/');
    sub = parts{1};
    ses = parts{2};
    dwi_dir = fullfile(datadir, dirname, 'dwi');
    anat_dir = fullfile(anat_proc_dir, sub, ses, 'anat');
    surf_dir = fullfile(anat_analysis_dir, sub, ses, 'anat');
    dirname_out = fullfile(dirname_reg, sub, ses);
elseif strcmp(output_org, 'bids')
    parts = strsplit(dirname, '_');
    subj_bids = map_participant_id(parts{3});
    ses_bids  = map_session_id(parts{4}); 
    dirname_out = fullfile(dirname_reg, subj_bids, ses_bids);
else
    dirname_out = sprintf('%s/%s', dirname_reg, strrep(dirname, 'DTIPROC', 'DTIREG'));
end

% per-variable outputs: <dirname_out>/<modality>/<sub>_<ses>_[hemi-<h>_]atlas-<label>_[desc-<d>_]<suffix>.mat
if bids_input
    sub_out = sub; ses_out = ses;
elseif strcmp(output_org, 'bids')
    sub_out = subj_bids; ses_out = ses_bids;
else
    if save_vars
        fprintf(1,'save_vars needs output_org=''bids''; per-variable files not written\n');
    end
    save_vars = false; sub_out = ''; ses_out = '';
end
atlas_label = lower(strtok(atlas_id, '_')); % atlas entity of the per-variable file names
al = ['atlas-' atlas_label];
fname_var = @(modality, name) fullfile(dirname_out, modality, sprintf('%s_%s_%s.mat', sub_out, ses_out, name));

if ssflag
    fname_reg = sprintf('%s/DT_reg_%s_ss.mat',dirname_out,atlas_id);
else
    fname_reg = sprintf('%s/DT_reg_%s.mat',dirname_out,atlas_id);
end

if ~bids_input && isempty(dirname_fsico)
    dirname_fsico = strrep(strrep(dirname_fs,'FSURF', 'FSICO'),'fsurf', 'fsico');
end
fname_reg_ico = strrep(fname_reg,'.mat', '_ico.mat');
fname_reg_labels = strrep(fname_reg,'.mat', '_labels.mat');
fname_reg_corr = strrep(fname_reg,'.mat', '_corr.mat');
fname_reg_synth = strrep(fname_reg,'.mat', '_synth.mat');
fname_reg_rsi = strrep(fname_reg,'.mat', '_rsi.mat');

logisticfun = @(x,a,b) (1-exp(-x/-(a/log(1-0.5^(1/b))))).^b;

fprintf(1,'fname_reg = %s\n',fname_reg);

if strcmp(channels, 'struct')
    outfiles = 'struct';
end

flist_out = {fname_reg fname_reg_corr};
if any(strcmp(outfiles, 'rsi'))
    flist_out = cat(2, flist_out, fname_reg_rsi);
end
if any(strcmp(outfiles, 'ico'))
    flist_out = cat(2, flist_out, fname_reg_ico);
end
if any(strcmp(outfiles, 'synth'))
    flist_out = cat(2, flist_out, fname_reg_synth);
end
if any(strcmp(outfiles, 'labels'))
    flist_out = cat(2, flist_out, fname_reg_labels);
end
if any(strcmp(outfiles, 'all'))
    flist_out = cat(2, flist_out, fname_reg_rsi, fname_reg_ico, fname_reg_labels, fname_reg_synth);
end
if any(strcmp(outfiles, 'struct'))
    flist_out = cat(2, flist_out, fname_reg_ico, fname_reg_labels, fname_reg_synth);
end

flist_out_written = dir(sprintf('%s/DT_reg_%s*.mat',dirname_out,atlas_id));
flist_out_written = strcat(dirname_out, '/', {flist_out_written.name});
flist_out_towrite = setdiff(flist_out, flist_out_written);

fname_reg_check = dir(fname_reg);
if ~isempty(fname_reg_check)
    fname_reg_size = fname_reg_check.bytes;
else
    fname_reg_size = 0;
end

if any(~strcmp(channels, 'struct'))
    diff_flag = true;
else
    diff_flag = false;
end
if diff_flag == false
    rescaling_dMRI = false;
end 

% per-variable outputs in blocks, each complete when its files below exist (the last it writes); a rerun
%   registers again (the same warp at a fixed thread count) and writes only the incomplete blocks
has_out = @(f) any(strcmp(outfiles, 'all')) || any(strcmp(outfiles, f));
blk_on = struct('warp', true, 'anat', true, 'dwi', true, 'surf', has_out('ico'), ...
    'fiber', has_out('labels'), 'aseg', has_out('labels'), 'aparcaseg', has_out('labels'));
blk_last = struct();
blk_last.warp = {fname_var('warp', [al '_Mregnuaf']), fname_var('warp', [al '_corrvec'])};
blk_last.anat = {fname_var('anat', [al '_wm'])};
blk_last.dwi = {};
blk_last.surf = {fname_var('anat', ['hemi-R_' al '_desc-white_vertices'])};
blk_last.fiber = {fname_var('dwi', [al '_desc-fiber_roi'])};
blk_last.aseg = {fname_var('anat', [al '_desc-aseg_roi'])};
blk_last.aparcaseg = {fname_var('anat', [al '_desc-aparcaseg_roi'])};
% no fiber tract file (NIfTI inputs): the fiber block writes no file and is recorded as not run
fiber_missing = bids_input && has_out('labels') && ...
    isempty(TractQuant_bids_file(dwi_dir, '*_atlas-at_probseg.nii.gz', false));
if fiber_missing
    blk_last.fiber = {};
end
if diff_flag && has_out('rsi') && ~ssflag
    blk_last.dwi = {fname_var('dwi', [al '_mf'])};
elseif diff_flag
    blk_last.dwi = {fname_var('dwi', [al '_vols'])};
end
% the synthesized nu is written by the dwi block but into anat/: anat/ removed, the dwi block reruns too
if diff_flag && has_out('synth')
    blk_last.dwi{end+1} = fname_var('anat', [al '_desc-synth_nu']);
end
mat_todo = save_mat && (~exist(fname_reg,'file') || fname_reg_size<1 || ~isempty(flist_out_towrite));
% each .mat is written only when missing (or empty) or forced: a rerun for missing outputs leaves complete files alone
write_mat = @(f) save_mat && (force || ismember(f, flist_out_towrite) || (strcmp(f, fname_reg) && fname_reg_size<1));
blk_names = fieldnames(blk_on)';
blk_todo = struct();
for b = blk_names
    files = blk_last.(b{1});
    incomplete = save_vars && ~isempty(files) && ~all(cellfun(@(f) exist(f, 'file') == 2, files));
    blk_todo.(b{1}) = blk_on.(b{1}) && (force || mat_todo || incomplete);
end
any_todo = any(cellfun(@(b) blk_todo.(b), blk_names));
% the ROI loops' _rb/_af copies go to the labels .mat only
keep_rbaf = write_mat(fname_reg_labels);

errs = struct('reg', '', 'warp', '', 'anat', '', 'dwi', '', 'surf', '', 'fiber', '', 'aseg', '', ...
    'aparcaseg', '', 'labels_mat', '', 'tfmri', '', 'dwiseries', '', 'notrun', '');
if fiber_missing
    errs.notrun = sprintf('fiber: not run: no *_atlas-at_probseg.nii.gz in %s', dwi_dir);
end
first_ME = [];
reg_done = false;
reg_new = false;
% the saved warp can be reused when the warp block is complete (checked further once the atlas is loaded)
reuse_warp = save_vars && ~force && ~mat_todo && ~blk_todo.warp;
rd_warp = @(name) getfield(load(fname_var('warp', [al '_' name])), 'measmat');
if any_todo
    fprintf(1,'Registering %s to %s; blocks to write: %s\n', dirname, atlas_id, ...
        strjoin(blk_names(cellfun(@(b) blk_todo.(b), blk_names)), ' '));
    tReg = tic;
    try % registration: the warp and the warped volumes; the blocks below write them
        fname_atlas_h5  = sprintf('%s/atlas_dspace_%s.h5',  dirname_atlas, atlas_id);
        fname_atlas_mat = sprintf('%s/atlas_dspace_%s.mat', dirname_atlas, atlas_id);
        if exist(fname_atlas_h5, 'file')
            atlas_dspace = load_h5(fname_atlas_h5, 'atlas_dspace');
        else
            tmp = load(fname_atlas_mat, 'atlas_dspace');
            atlas_dspace = tmp.atlas_dspace;
        end
        M_atl = atlas_dspace.M_atl;
        % atlas mask on the subsampled grid, as the concatenated volmat rows
        ivec_mask = find(subsample_volume(atlas_dspace.vol_mask_aseg) >= 0.5);
        mv = @(vol) struct('measmat', reg_mask_vector(vol, ivec_mask));
        % reuse the saved warp only if it is double (not an older single-precision run) and made with this atlas mask
        warp_names = {'di1vol1', 'di2vol1', 'di3vol1', 'parvecaf', 'mincostaf', 'MregT1nu', 'Mregnuaf', 'Mregnurb', ...
            'maskchecksum'};
        if reuse_warp && ~all(cellfun(@(n) exist(fname_var('warp', [al '_' n]), 'file') == 2, warp_names))
            reuse_warp = false;
            fprintf(1,'saved warp incomplete: registering anew\n');
        end
        if reuse_warp
            w = whos('-file', fname_var('warp', [al '_di1vol1']));
            if ~strcmp(w.class, 'double')
                reuse_warp = false;
                fprintf(1,'saved warp is %s, not double: registering anew\n', w.class);
            elseif ~strcmp(rd_warp('maskchecksum'), reg_mask_checksum(ivec_mask))
                reuse_warp = false;
                fprintf(1,'saved warp was made with another atlas mask: registering anew\n');
            end
        end
        % a new registration rewrites every block (all outputs from one warp); the completion files go first,
        %   so an interrupted run is not taken as complete
        if ~reuse_warp
            for b = blk_names
                blk_todo.(b{1}) = blk_on.(b{1});
                for f = blk_last.(b{1})
                    if blk_todo.(b{1}) && exist(f{1}, 'file')
                        delete(f{1});
                    end
                end
            end
            fprintf(1,'new registration; every block is written\n');
        else
            fprintf(1,'saved warp reused; blocks to write: %s\n', ...
                strjoin(blk_names(cellfun(@(b) blk_todo.(b), blk_names)), ' '));
        end
        write_force = force || ~reuse_warp;
        wv = @(modality, name, S) reg_write_var(fname_var(modality, [al '_' name]), S, write_force);

        if iscell(atlas_dspace.muvols_T1)
            if isempty(age)
                error('Age must be specified for dynamic atlas');
            else
                muvols = TractQuant_atlas_interp(atlas_dspace,'muvols',sexilist,age);
                muvols_T1 = TractQuant_atlas_interp(atlas_dspace,'muvols_T1',sexilist,age);
                muvols_b0 = TractQuant_atlas_interp(atlas_dspace,'muvols_b0',sexilist,age);
                muvols_MF = TractQuant_atlas_interp(atlas_dspace,'muvols_MF',sexilist,age);
                muvols_wm = TractQuant_atlas_interp(atlas_dspace,'muvols_wm',sexilist,age);
                if isfield(atlas_dspace,'muvols_gm_new')
                    muvols_gm = TractQuant_atlas_interp(atlas_dspace,'muvols_gm_new',sexilist,age);
                else
                    muvols_gm = TractQuant_atlas_interp(atlas_dspace,'muvols_gm',sexilist,age);
                end
            end 
        else
            muvols = mean(mean(atlas_dspace.muvols,6),5); % Should allow for specific age + sex, rather than averaging across
            muvols_T1 = mean(mean(atlas_dspace.muvols_T1,5),4);
            muvols_b0 = mean(mean(atlas_dspace.muvols_b0,5),4);
            muvols_MF = [];
            if isfield(atlas_dspace,'muvols_MF')
                muvols_MF = mean(mean(atlas_dspace.muvols_MF,6),5); % Should allow for specific age + sex, rather than averaging across
            end
            if isfield(atlas_dspace,'muvols_wm')
                muvols_wm = mean(mean(atlas_dspace.muvols_wm,5),4);
                if isfield(atlas_dspace,'muvols_gm_new')
                    muvols_gm = mean(mean(atlas_dspace.muvols_gm_new,5),4);
                else
                    muvols_gm = mean(mean(atlas_dspace.muvols_gm,5),4);
                end
            end
        end 
        muvols_T1_ctx = ctx_mgh2ctx(muvols_T1,M_atl);
        volsz_atl = size(muvols);
        voxsz = prod(sqrt(sum(M_atl(1:3,1:3).^2,1)));

        % the registration fits the atlas wm and gm (affine) and uses them as channels (nonlinear)
        if ~exist('muvols_wm', 'var')
            error('atlas_dspace_%s has no muvols_wm, which the registration needs', atlas_id);
        end
        threshval = 0.5*median(muvols_b0(muvols_wm>0.5));

        smf  = 40; 
        wvol = max(0,real(smooth3d(real(smooth3d(real(smooth3d(muvols_b0,smf,smf,smf))>threshval,smf,smf,smf))>0.1,smf,smf,smf))-0.1);
        smf = 5;
        binvol_brain = imopen(real(smooth3d(muvols_b0.*wvol,smf,smf,smf))>threshval,ones(3,3,3));
        conn = 6;
        CC = bwconncomp(binvol_brain,conn);
        [sv si] = sort(cellfun(@length,CC.PixelIdxList),'descend');
        binvol_brain = false(size(binvol_brain));
        binvol_brain(CC.PixelIdxList{si(1)}) = true; % Get rid of eyes and mouth
        binvol_brain = imclose(binvol_brain,ones(round(14/voxsz*[1 1 1])));
        smf  = 20;
        wvol_brain = max(0,real(smooth3d(binvol_brain,smf,smf,smf))-0.1)/(1-0.1);

        % Read in T1 (nu) and aseg from FS dir
        fname_nu = sprintf('%s/mri/nu.mgz',dirname_fs);
        vol_nu_ctx = QD_ctx_load_mgh(fname_nu);
        [vol_nu  M_nu] = ctx_ctx2mgh(vol_nu_ctx);
        fname_aseg = sprintf('%s/mri/aseg.mgz',dirname_fs);
        vol_aseg_ctx = QD_ctx_load_mgh(fname_aseg);
        fname_aparcaseg = sprintf('%s/mri/aparc+aseg.mgz',dirname_fs);
        vol_aparcaseg_ctx = QD_ctx_load_mgh(fname_aparcaseg);
        fname_wmparc = sprintf('%s/mri/wmparc.mgz',dirname_fs);
        vol_wmparc_ctx = QD_ctx_load_mgh(fname_wmparc);

        % Read in T2 (optional)
        if bids_input
            fname_T2 = TractQuant_bids_file(anat_dir, '*_rec-norm_*_T2w.nii.gz', false); % rec-norm where there is one
            if isempty(fname_T2), fname_T2 = TractQuant_bids_file(anat_dir, '*_T2w.nii.gz', false); end
        else
            dirname_proc = [strrep(datadir,'proc_dti', 'proc') '/' strrep(dirname,'DTIPROC', 'MRIPROC')];
            fname_T2 = sprintf('%s/T2w_res.mgz',dirname_proc);
        end
        vol_T2_ctx = [];
        if ~isempty(fname_T2) && exist(fname_T2,'file')
            vol_T2_ctx = load_ctx(fname_T2);
        end

        % Compute label masks % Should update to use aparc+aseg or wmparc instead
        % Also update gm labels, update labellist_gm to also include cerebellar GM -- manage old vs. new version in reg and atlas building
        vol_bm_ctx = vol_wmparc_ctx;
        vol_bm_ctx.imgs = 1.0*imclose(vol_wmparc_ctx.imgs>0,ones(round(15/voxsz*[1 1 1])));
        vol_wm_ctx = vol_wmparc_ctx;
        vol_wm_ctx.imgs = 1.0*ismember(vol_wmparc_ctx.imgs,labellist_wm);
        vol_gm_ctx = vol_wmparc_ctx;
        vol_gm_ctx.imgs = 1.0*ismember(vol_wmparc_ctx.imgs,labellist_gm);
        vol_lv_ctx = vol_wmparc_ctx;
        vol_lv_ctx.imgs = 1.0*ismember(vol_wmparc_ctx.imgs,labellist_lv);

        if bids_input
            DTcalc = TractQuant_bids_dti(dwi_dir);
            % DWI is in T1w space, so the T1w is resampled onto the DWI grid with the identity
            fname_T1 = TractQuant_bids_file(anat_dir, '*_rec-norm_*_T1w.nii.gz', false); % rec-norm where there is one
            if isempty(fname_T1), fname_T1 = TractQuant_bids_file(anat_dir, '*_T1w.nii.gz'); end
            [vol_T1, M_T1] = niftiread_amd(fname_T1);
            vol_T1_ctx = vol_resample_amd(ctx_mgh2ctx(single(vol_T1), M_T1), ...
                ctx_mgh2ctx(zeros(size(DTcalc.DTmeas.volFA), 'single'), DTcalc.M), eye(4), 1);
            dti_found = true;
        else
            if ssflag
                  dirname_DTcalc = sprintf('%s/%s/DTcalc_ss',datadir,dirname);
                  dirname_AtlasTrack = sprintf('%s/%s/AtlasTrack_ss',datadir,dirname);
                  flist = dir(sprintf('%s/*_ss_meas.mat',dirname_DTcalc));
                  flist = {flist.name};
            else
                dirname_DTcalc = sprintf('%s/%s/DTcalc_full',datadir,dirname);
                if ~exist(dirname_DTcalc,'dir')
                    dirname_DTcalc = sprintf('%s/%s/DTcalc',datadir,dirname);
                end
                dirname_AtlasTrack = sprintf('%s/%s/AtlasTrack_full',datadir,dirname);
                if ~exist(dirname_AtlasTrack,'dir')
                    dirname_AtlasTrack = sprintf('%s/%s/AtlasTrack',datadir,dirname);
                end
                flist = dir(sprintf('%s/*_crev_corr_regT1_wmbc_DT_minb2000_flex_full_meas.mat',dirname_DTcalc)); % Works for UKB
                flist = {flist.name};
                if isempty(flist)
                    flist = dir(sprintf('%s/*_corr_regT1_wmbc_DT_minb2000_flex_full_meas.mat',dirname_DTcalc)); % Works for ABCD R4
                    flist = {flist.name};
                end
                if isempty(flist) % Use non-full version as backup
                    flist = dir(sprintf('%s/*_crev_corr_regT1_DT_minb2000_flex_*_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
                if isempty(flist)
                    flist = dir(sprintf('%s/*_crev_corr_regT1_DT_minb2000_flex_full_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
                if isempty(flist)
                    flist = dir(sprintf('%s/*_crev_corr_regT1_DT_minb2000_flex_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
                if isempty(flist)
                    flist = dir(sprintf('%s/*_crev_corr_regT1_DT_minb2000_flex_nonlin_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
                if isempty(flist)
                    flist = dir(sprintf('%s/*_crev_corr_regT1_DT_minb2000_maxb1100_flex_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
                if isempty(flist)
                    flist = dir(sprintf('%s/*_crev_corr_*_meas.mat',dirname_DTcalc));
                    flist = {flist.name};
                end
            end
            if isempty(flist)
                fprintf(1,'No %s/*_meas.mat file found\n',dirname_DTcalc);
            end
            dti_found = ~isempty(flist);
            if dti_found
                DTcalc = load(sprintf('%s/%s',dirname_DTcalc,flist{1}));
                vol_T1_ctx = QD_ctx_load_mgh(sprintf('%s/T1_resDTI.mgh',dirname_AtlasTrack)); % T1 in dMRI space
            end
        end

        if ~dti_found && diff_flag
            error('No DTcalc directory found');
        end
        if dti_found
            M_dti = DTcalc.M;

            % Register nu to T1
            wvol_T1_ctx = vol_T1_ctx;
            wvol_T1_ctx.imgs(:) = 1;
            tic
            if reuse_warp
                M_reg_T1_nu = rd_warp('MregT1nu');
            else
                [M_reg_T1_nu, min_cost, sf, moving_res_ctx] = rbreg_vol2vol_icorr_mask_amd(vol_T1_ctx,vol_nu_ctx,wvol_T1_ctx,false,2); % This is much slower than it needs to be -- fix mstep option
            end
            toc
        end

        if exist('muvols_wm', 'var') % Use label masks for registration
            % Test new affine registration method with gm + wm -- seems to work best -- get rid of stochastic component, or use multi-start? -- check reproducibility
            vol_tmp_ctx = vol_wm_ctx;
            vol_tmp_ctx.imgs = vol_wm_ctx.imgs + vol_gm_ctx.imgs;
            if reuse_warp
                regStruct_nu_to_muvols = struct('parvec_af', rd_warp('parvecaf'), 'min_cost_af', rd_warp('mincostaf'), ...
                    'M_atl_to_vol_af', rd_warp('Mregnuaf'), 'M_atl_to_vol_rb', rd_warp('Mregnurb'));
            else
                [M_Atl_to_Subj,regStruct_nu_to_muvols,vol_af] = register_volumes_affine(vol_tmp_ctx,ctx_mgh2ctx(muvols_wm+muvols_gm,M_atl)); % Should check whis with purposely manipulated registration, with known registration matrix
            end

            parvec_af = regStruct_nu_to_muvols.parvec_af; % Save affine reg parameter vec
            min_cost_af = regStruct_nu_to_muvols.min_cost_af;


            if diff_flag
                M_reg_af = inv(M_reg_T1_nu)*regStruct_nu_to_muvols.M_atl_to_vol_af; % Where is this used???
                M_reg_rb = inv(M_reg_T1_nu)*regStruct_nu_to_muvols.M_atl_to_vol_rb;
            else
                M_reg_T1_nu = [];
                M_reg_af = [];
                M_reg_rb = [];
            end
            M_reg_nu_af = regStruct_nu_to_muvols.M_atl_to_vol_af;
            M_reg_nu_rb = regStruct_nu_to_muvols.M_atl_to_vol_rb;

            % Perform affine resampling of all (should be combined into single operation!)
            volresfun_af = @(x)ctx_ctx2mgh(vol_resample_amd(ctx_mgh2ctx(x,M_dti),muvols_T1_ctx,M_reg_af,1));
            volresfun_rb = @(x)ctx_ctx2mgh(vol_resample_amd(ctx_mgh2ctx(x,M_dti),muvols_T1_ctx,M_reg_rb,1));
        	volresfun_nu_af = @(x)ctx_ctx2mgh(vol_resample_amd(ctx_mgh2ctx(x,M_nu),muvols_T1_ctx,M_reg_nu_af,1));
            volresfun_nu_rb = @(x)ctx_ctx2mgh(vol_resample_amd(ctx_mgh2ctx(x,M_nu),muvols_T1_ctx,M_reg_nu_rb,1));

            vol_bm_rb = single(volresfun_nu_rb(vol_bm_ctx.imgs));
            vol_wm_rb = single(volresfun_nu_rb(vol_wm_ctx.imgs));
            vol_gm_rb = single(volresfun_nu_rb(vol_gm_ctx.imgs));
            vol_lv_rb = single(volresfun_nu_rb(vol_lv_ctx.imgs));
            vol_bm_af = single(volresfun_nu_af(vol_bm_ctx.imgs));
            vol_wm_af = single(volresfun_nu_af(vol_wm_ctx.imgs));
            vol_gm_af = single(volresfun_nu_af(vol_gm_ctx.imgs));
            vol_lv_af = single(volresfun_nu_af(vol_lv_ctx.imgs));

            if diff_flag % Read in DTcalc data
                vol_FA = single(DTcalc.DTmeas.volFA);
                vol_b0 = single(DTcalc.DTmeas.volb0);
                vol_E = single(DTcalc.DTmeas.volE);
                vol_T = single(DTcalc.DTmeas.volT);
                vol_V = abs(single(DTcalc.DTmeas.volV)); % Avoid arbitrary sign flip -- only orientation matters
                vol_MD = mean(vol_E,4);
                vol_LD = squeeze(DTcalc.DTmeas.volE(:,:,:,1));
                vol_TD = mean(DTcalc.DTmeas.volE(:,:,:,2:3),4);
                
                vol_T1_rb = single(volresfun_rb(vol_T1_ctx.imgs));
                vol_T_rb = single(volresfun_rb(vol_T));
                vol_V_rb = single(volresfun_rb(vol_V));
                vol_E_rb = single(volresfun_rb(vol_E));
                vol_FA_rb = single(volresfun_rb(vol_FA));
                vol_b0_rb = single(volresfun_rb(vol_b0));
                vol_MD_rb = mean(vol_E_rb,4);
                vol_LD_rb = squeeze(vol_E_rb(:,:,:,1));
                vol_TD_rb = mean(vol_E_rb(:,:,:,2:3),4);
            else
                vol_T1_rb = [];
                vol_T_rb = [];
                vol_V_rb = [];
                vol_E_rb = [];
                vol_FA_rb = [];
                vol_b0_rb = [];
                vol_MD_rb = [];
                vol_LD_rb = [];
                vol_TD_rb = [];
            end
            vol_nu_rb = single(volresfun_nu_rb(vol_nu_ctx.imgs));
            if ~isempty(vol_T2_ctx)
                vol_T2_rb = single(volresfun_nu_rb(vol_T2_ctx.imgs));
            else
                vol_T2_rb = [];
            end

            if diff_flag
                vol_T1_af = single(volresfun_af(vol_T1_ctx.imgs));
                vol_T_af = single(volresfun_af(vol_T));
                vol_V_af = single(volresfun_af(vol_V));
                vol_E_af = single(volresfun_af(vol_E));
                vol_FA_af = single(volresfun_af(vol_FA));
                vol_b0_af = single(volresfun_af(vol_b0));
                vol_MD_af = mean(vol_E_af,4);
                vol_LD_af = squeeze(vol_E_af(:,:,:,1));
                vol_TD_af = mean(vol_E_af(:,:,:,2:3),4);
            else
                vol_T1_af = [];
                vol_T_af = [];
                vol_V_af = [];
                vol_E_af = [];
                vol_FA_af = [];
                vol_b0_af = [];
                vol_MD_af = [];
                vol_LD_af = [];
                vol_TD_af = [];
            end
            vol_nu_af = single(volresfun_nu_af(vol_nu_ctx.imgs));
            if ~isempty(vol_T2_ctx)
                vol_T2_af = single(volresfun_nu_af(vol_T2_ctx.imgs));
            else
                vol_T2_af = [];
            end

            if diff_flag
                if ~ssflag % Process RSI data, if it exists
                    vol_MF = [];
                    vol_MF_reg = [];
                    if bids_input
                        fname_rsi = TractQuant_bids_file(dwi_dir, '*_rsicoef.nii.gz');
                        vol_MF_full = double(niftiread(fname_rsi));
                        rsi_info = jsondecode(fileread(strrep(fname_rsi, '.nii.gz', '.json')));
                        nframes_trans = (rsi_info.SHOrder+1)*(rsi_info.SHOrder+2)/2;
                        niso_rsi = rsi_info.NumberOfCoefficients - rsi_info.NumADCTrans*nframes_trans; % isotropic l=0 frames, free last
                        if niso_rsi < 1 || ~rsi_info.IsoFreeFlag || size(vol_MF_full,4) ~= rsi_info.NumberOfCoefficients
                            error('%s: %d frames, sidecar NumberOfCoefficients %d, %d isotropic frames, IsoFreeFlag %d; registration needs a free-water frame', ...
                                fname_rsi, size(vol_MF_full,4), rsi_info.NumberOfCoefficients, niso_rsi, rsi_info.IsoFreeFlag);
                        end
                        SH_order_rsi = [repmat(rsi_info.SHOrder, 1, rsi_info.NumADCTrans) zeros(1, niso_rsi)];
                        if numel(SH_order_rsi) ~= numel(compname_rsi) % calcRSI needs one name per compartment; fail before any output is written
                            error('%s: %d RSI compartments (sidecar), %d compartment names (compname_rsi)', fname_rsi, numel(SH_order_rsi), numel(compname_rsi));
                        end
                    else
                        dirname_RSIcalc = sprintf('%s/%s/RSIcalc_full',datadir,dirname);
                        if ~exist(dirname_RSIcalc,'dir')
                            dirname_RSIcalc = sprintf('%s/%s/RSIcalc',datadir,dirname);
                        end
                        flist = dir(sprintf('%s/*_wmbc_*flex_res_hind_free_fit.mat',dirname_RSIcalc)); % Look for wmbc version
                        flist = {flist.name};
                        if isempty(flist) % If _free doesn't exist, read in whaever's there
                            flist = dir(sprintf('%s/*_flex_res_hind_free_fit.mat',dirname_RSIcalc));
                            flist = {flist.name};
                        end
                        if isempty(flist) % If _free doesn't exist, read in whaever's there
                            flist = dir(sprintf('%s/*_flex_res_*_fit.mat',dirname_RSIcalc));
                            flist = {flist.name};
                        end
                        ivec = find(cellfun(@(x)contains(x,'free_fit'),flist));
                        if length(ivec)>0
                            flist = flist(ivec(1));
                        end
                        if isempty(flist)
                            error('No RSI fit (*_fit.mat) found in %s', dirname_RSIcalc);
                        end
                        tmp = load(sprintf('%s/%s',dirname_RSIcalc,flist{1}));
                        vol_MF_full = tmp.RSIfit.volMF;
                    end
                    vol_MF = single(vol_MF_full);
                    vol_MF_rb = single(volresfun_rb(vol_MF_full));
                    vol_MF_af = single(volresfun_af(vol_MF_full));
                end
            end

            % Scale vol_b0 intensities, make vols
            if diff_flag
                threshval = median(vol_b0_af(wvol_brain>0.5));
                sf_b0 = threshval;
                vol_bm = vol_bm_ctx.imgs;
                vol_w0_tmp = (bwdist(imclose(vol_bm>0.5,ones(round(2/voxsz*[5 5 5]))))<=5);
                vol_w0_rb = single(logisticfun(vol_b0_rb/sf_b0,0.5,3).*vol_FA_rb.*volresfun_nu_rb(vol_w0_tmp));
                vol_w0_af = single(logisticfun(vol_b0_af/sf_b0,0.5,3).*vol_FA_af.*volresfun_nu_af(vol_w0_tmp));
                vols_rb = repmat(vol_w0_rb,[1 1 1 3]).*abs(squeeze(vol_V_rb(:,:,:,1,:)));
                vols_af = repmat(vol_w0_af,[1 1 1 3]).*abs(squeeze(vol_V_af(:,:,:,1,:)));
            else
                vols_rb = [];
                vols_af = [];
            end

            tmp1 = {};
            tmp2 = {};

            if strcmp(channels, 'all')
                dim_diff = [rsi_frame_index(SH_order_rsi,1,0) rsi_frame_index(SH_order_rsi,1,2) ...
                            rsi_frame_index(SH_order_rsi,2,0) rsi_frame_index(SH_order_rsi,numel(SH_order_rsi),0)]; % C1 l0, C1 l2, C2 l0, free l0
            elseif any(contains(channels, 'mf'))
                idx_diff = find(contains(channels, 'mf'));
                channels_diff = channels(idx_diff);
                dim_diff = cell2mat_amd(extractAfter(channels_diff, 'mf'));
            else
                dim_diff = [];
            end
            if diff_flag
                if length(dim_diff)>0
                    for dimi = dim_diff
                        tmp1 = cat(2,tmp1,{vol_MF_af(:,:,:,dimi)});
                        tmp2 = cat(2,tmp2,{muvols_MF(:,:,:,dimi)});
                    end
          	    else % Use original "color-coded FA" for reg
          	        for dimi = 1:size(vols_af,4)
                	  	tmp = vols_af(:,:,:,dimi);
                	  	tmp1 = cat(2,tmp1,{tmp});
                        tmp2 = cat(2,tmp2,{muvols(:,:,:,dimi)});
        	        end
                end
            end

            % Fix scaling of dMRI data -- check why it's off to start with
            if rescaling_dMRI
                ivec_brain = find(wvol_brain>0.5);
                for i = 1:length(tmp1) % Scale per frame
                    disp(median(abs(tmp2{i}(ivec_brain)))/median(abs(tmp1{i}(ivec_brain))))
                    sf_dmri = median(abs(tmp2{i}(ivec_brain)))/median(abs(tmp1{i}(ivec_brain)));
                    tmp1{i} = sf_dmri*tmp1{i};
                end
            end

            vol_T2star_res_nu = [];
            if exist('dirname_swi', 'var') && ~isempty(dirname_swi) && exist('subjid', 'var') % Read in T2star
                fname_T2star = sprintf('%s/%s_T2star.nii.gz',dirname_swi, subjid);
                if exist(fname_T2star,'file')
                    [vol_T2star M_T2star] = niftiread_amd(fname_T2star);
                    vol_T2star_ctx = ctx_mgh2ctx(vol_T2star,M_T2star);
                    vol_T2star_res_nu = vol_resample(vol_T2star_ctx,vol_nu_ctx,eye(4));
                else
                    fprintf(1,'file %s not found\n',fname_T2star);
                end
            end

            sf_T1 = 110;
            sf_nu = median(vol_nu_af(find(vol_wm_af>0.5))); % Use observed intensities within wm-mask

            tmp1 = cat(2,tmp1,{vol_nu_af/sf_nu});
            tmp2 = cat(2,tmp2,{muvols_T1/sf_T1});

            tmp1 = cat(2,tmp1,{vol_wm_af});
            tmp2 = cat(2,tmp2,{muvols_wm}); % Use wm mask for reg
            tmp1 = cat(2,tmp1,{vol_gm_af});
            tmp2 = cat(2,tmp2,{muvols_gm}); % Use gm mask for reg (muvols_gm_new when the atlas has it)

            lambdas2 = lambdas2*2/voxsz;
            smfacts1 = smfacts1*2/voxsz;
            spacings = round(2/voxsz*ones(size(smfacts1))); % Scale regularization params according to atlas voxel size -- not sure if it should be linear

            smf  = 20;
            wvol_nonlinreg = max(0.1,max(0.2*real(smooth3d(bwdist(binvol_brain)<5,smf,smf,smf)),1.0*real(smooth3d(bwdist(binvol_brain)<1,smf,smf,smf))));

            di1vol0 = [];
            di2vol0 = [];
            di3vol0 = []; % Ignore dct, start with affine

            smfacts2 = smfacts1;
            if reuse_warp
                di1vol1 = rd_warp('di1vol1');
                di2vol1 = rd_warp('di2vol1');
                di3vol1 = rd_warp('di3vol1');
            else
                [di1vol1,di2vol1,di3vol1] = NonlinRegisterVolumes_mc(tmp1,tmp2,lambdas0,lambdas1,lambdas2,smfacts1,smfacts2,spacings,repmat({wvol_nonlinreg},size(tmp1)),di1vol0,di2vol0,di3vol0,plotflag,1); % Use less tight wvol
            end

            D_fwd = cat(4,di2vol1,di1vol1,di3vol1); % Note that dimensions 1 and 2 are swapped!

            volresfun_reg = @(x,y)ctx_ctx2mgh(volwarp_fwd(ctx_mgh2ctx(x,M_dti),muvols_T1_ctx,M_reg_af,D_fwd,y));
            volresfun_nu_reg = @(x,y)ctx_ctx2mgh(volwarp_fwd(ctx_mgh2ctx(x,M_nu),muvols_T1_ctx,M_reg_nu_af,D_fwd,y));

            vol_nu_reg = volresfun_nu_reg(vol_nu,1);
            if ~isempty(vol_T2_ctx)
                vol_T2_reg = volresfun_nu_reg(vol_T2_ctx.imgs,2);
            else
                vol_T2_reg = [];
            end
            vol_bm_reg = volresfun_nu_reg(vol_bm_ctx.imgs,1);
            vol_wm_reg = volresfun_nu_reg(vol_wm_ctx.imgs,1);
            vol_gm_reg = volresfun_nu_reg(vol_gm_ctx.imgs,1);
            vol_lv_reg = volresfun_nu_reg(vol_lv_ctx.imgs,1);
            if diff_flag
                vol_b0_reg = volresfun_reg(vol_b0,2);
                vol_T1_reg = volresfun_reg(vol_T1_ctx.imgs,2);
                vol_FA_reg = volresfun_reg(vol_FA,1);
                vol_MD_reg = volresfun_reg(vol_MD,1);
                vol_T_reg = volresfun_reg(vol_T,1);
                vol_E_reg = volresfun_reg(vol_E,1);
                vol_LD_reg = volresfun_reg(vol_LD,1);
                vol_TD_reg = volresfun_reg(vol_TD,1);
            else
                vol_b0_reg = [];
                vol_T1_reg = [];
                vol_FA_reg = [];
                vol_MD_reg = [];
                vol_T_reg = [];
                vol_E_reg = [];
                vol_LD_reg = [];
                vol_TD_reg = [];
            end
        	if exist('vol_MF', 'var')
          	  vol_MF_reg = volresfun_reg(vol_MF,1);
        	end
            if exist('vol_V', 'var')
                vol_V_reg = volresfun_reg(vol_V,1);
            else
                vol_V_reg = [];
            end
            if ~isempty(vol_b0_reg)
                vol_w0_reg = single(logisticfun(vol_b0_reg/sf_b0,0.5,3).*vol_FA_reg.*volresfun_nu_reg(vol_w0_tmp,1));
                vols_reg = repmat(vol_w0_reg,[1 1 1 3]).*abs(squeeze(vol_V_reg(:,:,:,1,:))); % Need to clean up DTI estimates!! -- check into "speckle" noise
            else
                vol_w0_reg = [];
                vols_reg = [];
            end
            vol_T2star_rb = []; 
            vol_T2star_af = []; 
            vol_T2star_reg = [];
            if ~isempty(vol_T2star_res_nu) % Resample T2star
                vol_T2star_rb = single(volresfun_nu_rb(vol_T2star_res_nu.imgs));
                vol_T2star_af = single(volresfun_nu_af(vol_T2star_res_nu.imgs));
                vol_T2star_reg = volresfun_nu_reg(vol_T2star_res_nu.imgs,1); % Need to check if this works!
            end

            vol_nu_inbound = (bwdist(~imclose(vol_nu_reg>0,ones(round(2/voxsz*[5 5 5]))))>2/(4/voxsz));
            fracout_nu = sum(wvol(vol_nu_inbound==0))/sum(wvol(:)); % Fraction of nu volume outside mask
            if diff_flag
                vol_b0_inbound = (bwdist(~imclose(vol_b0_reg>0,ones(round(2/voxsz*[5 5 5]))))>2/(4/voxsz));
                vol_T1_inbound = (bwdist(~imclose(vol_T1_reg>0,ones(round(2/voxsz*[5 5 5]))))>2/(4/voxsz));
                fracout_b0 = sum(wvol(vol_b0_inbound==0))/sum(wvol(:)); % Fraction of b0 volume outside mask
                fracout_T1 = sum(wvol(vol_T1_inbound==0))/sum(wvol(:)); % Fraction of T1 volume outside mask
            else
                fracout_b0 = NaN;
                fracout_T1 = NaN;
            end

            fprintf(1,'fracout_b0=%f fracout_T1=%f fracout_nu=%f\n',fracout_b0,fracout_T1,fracout_nu);

            tmp1_reg = tmp1;
            for fi = 1:length(tmp1)
                tmp1_reg{fi} = movepixels(tmp1{fi},di1vol1,di2vol1,di3vol1,1);
            end

            if contains(atlas_id,'PING') || contains(atlas_id,'RBS') || contains(atlas_id,'ADRC') || contains(atlas_id,'VETSA')
                tmp_synth = load(reg_atlas_file(dirname_atlas, 'PING_synth_lookup.mat')); % What are these doing in the home directory??
            elseif contains(atlas_id,'ABCD')
                tmp_synth = load(reg_atlas_file(dirname_atlas, 'ABCD_synth_lookup.mat'));
            elseif contains(atlas_id,'UKB')
                tmp_synth = load(reg_atlas_file(dirname_atlas, 'UKB_synth_lookup.mat'));
            elseif contains(atlas_id,'HCP')
                tmp_synth = load(reg_atlas_file(dirname_atlas, 'HCP_synth_lookup.mat'));
            else
                tmp_synth = load(reg_atlas_file(dirname_atlas, 'ABCD_synth_lookup.mat'));
            end
            binvals_FA = tmp_synth.binvals_FA;
            binvals_MD = tmp_synth.binvals_MD;
            binvals_b0 = tmp_synth.binvals_b0;
            hmean_MD_FA_T1 = tmp_synth.hmean_MD_FA_T1_mu;
            if ~isempty(vol_FA_af) % Use MD and FA to synthesize -- should also apply mask -- compile "atlas" of vol_nu_synth_reg vs. vol_nu_reg
                vol_MD_af_log = log(max(vol_MD_af, 0)); % copy, so the saved vol_MD_af is unchanged
                vol_MD_af_log(~isfinite(vol_MD_af_log)) = 0;
                vol_nu_synth_af = single(reshape(interp2(binvals_FA, binvals_MD, hmean_MD_FA_T1', vol_FA_af(:), vol_MD_af_log(:), 'linear'), size(vol_nu_af)));
                vol_MD_reg_log = log(max(vol_MD_reg, 0)); % copy, so the saved vol_MD_reg is unchanged
                vol_MD_reg_log(~isfinite(vol_MD_reg_log)) = 0;
                vol_nu_synth_reg = single(reshape(interp2(binvals_FA,binvals_MD,hmean_MD_FA_T1',vol_FA_reg(:), vol_MD_reg_log(:), 'linear'), size(vol_nu_reg)));
                
            else
                vol_nu_synth_af = [];
                vol_nu_synth_reg = [];
            end

            ivec_brain = find(wvol_brain>0.5);
            if ~isempty(vol_nu_synth_reg)
                corr_nu_synth = nancorr(vol_nu_reg(ivec_brain),vol_nu_synth_reg(ivec_brain));
            else
                corr_nu_synth = NaN;
            end
            corr_nu_af = corr(vol_nu_af(ivec_brain),muvols_T1(ivec_brain));
            corr_nu_reg = corr(vol_nu_reg(ivec_brain),muvols_T1(ivec_brain));

            tReverseWarp = tic;
            [di1vol1_rev,di2vol1_rev,di3vol1_rev] = backwards2forwards(di1vol1,di2vol1,di3vol1);
            D_rev = cat(4,di2vol1_rev,di1vol1_rev,di3vol1_rev); % Note that dimensions 1 and two are swapped!
            toc(tReverseWarp);

            if isinteractive() % Test resampling back to rb space
                vol_nu_reg_ctx = ctx_mgh2ctx(vol_nu_reg,M_atl);
                vol_nu_rb_rev = ctx_ctx2mgh(volwarp_rev(ctx_mgh2ctx(vol_nu_reg,M_atl),vol_nu_reg_ctx,M_reg_af,D_rev,2));
                showVol(vol_nu_rb_rev,vol_nu_rb)
            end

            corrvec_old = NaN(1,length(tmp1)); % from the affine channels warped again (double interpolation), for comparison with earlier releases
            for dimi = 1:length(tmp1)
                corrvec_old(dimi) = corr(tmp1_reg{dimi}(ivec_brain),tmp2{dimi}(ivec_brain));
            end

            % registration channels resampled once from native space (same order as tmp1)
            vols_corr = {};
            if diff_flag
                if ~isempty(dim_diff)
                    vols_corr = arrayfun(@(d) vol_MF_reg(:,:,:,d), dim_diff, 'UniformOutput', false);
                else
                    vols_corr = arrayfun(@(d) vols_reg(:,:,:,d), 1:size(vols_reg,4), 'UniformOutput', false);
                end
            end
            vols_corr = [vols_corr, {vol_nu_reg, vol_wm_reg, vol_gm_reg}];
            corrvec = NaN(1,length(vols_corr));
            for dimi = 1:length(vols_corr)
                corrvec(dimi) = corr(double(vols_corr{dimi}(ivec_brain)), double(tmp2{dimi}(ivec_brain)));
            end

            fprintf(1,'corrvec = %s\n',num2str(corrvec,'%f '));
            fprintf(1,'corrvec_old = %s\n',num2str(corrvec_old,'%f '));

            dims_atl = size(muvols_T1);
            vol_atl_ctx = ctx_mgh2ctx(NaN(dims_atl),M_atl);

            M_reg_af2rb = inv(regStruct_nu_to_muvols.M_atl_to_vol_rb)*regStruct_nu_to_muvols.M_atl_to_vol_af;
            volresfun_reg2rb = @(x,y)ctx_ctx2mgh(volwarp_rev(ctx_mgh2ctx(x,M_atl),vol_atl_ctx,M_reg_af2rb,D_rev,y));
            volresfun_reg2af = @(x,y)ctx_ctx2mgh(volwarp_rev(ctx_mgh2ctx(x,M_atl),vol_atl_ctx,eye(4),D_rev,y));

            if isinteractive() && ~isempty(vol_T1_reg) % Test resampling or _reg data into _rb space: vol_T1_reg
                vol_T1_af2 = volresfun_reg2af(vol_T1_reg,2);
                showVol(vol_T1_af2,vol_T1_af) % Works!
                vol_T1_rb2 = volresfun_reg2rb(vol_T1_reg,2);
                showVol(vol_T1_rb2,vol_T1_rb) % Works!
            end

            if isinteractive() % Show registration channels next to the atlas: affine, forward warp, reverse warp
                tmp2_reg = tmp2;
                for fi = 1:length(tmp2)
                    tmp2_reg{fi} = movepixels(tmp2{fi},di1vol1_rev,di2vol1_rev,di3vol1_rev,1);
                end
                tmp_af = NaN([size(tmp1{1}) 2*length(tmp1)]);
                tmp_fwd = NaN([size(tmp1{1}) 2*length(tmp1)]);
                tmp_rev = NaN([size(tmp1{1}) 2*length(tmp1)]);
                for fi = 1:length(tmp1)
                    tmp_af(:,:,:,(fi-1)*2+[1 2]) = cat(4,tmp1{fi},tmp2{fi});
                    tmp_fwd(:,:,:,(fi-1)*2+[1 2]) = cat(4,tmp1_reg{fi},tmp2{fi});
                    tmp_rev(:,:,:,(fi-1)*2+[1 2]) = cat(4,tmp1{fi},tmp2_reg{fi});
                end
                showVol(tmp_af,binvol_brain,wvol_nonlinreg);
                showVol(tmp_fwd,binvol_brain,wvol_nonlinreg);
                showVol(tmp_rev);
            end


            if ~exist(dirname_out,'dir')
                mkdir(dirname_out);
            end

            [vol_JA_reg, vol_jac, vol_jac_rev] = reg_jacobian(di1vol1,di2vol1,di3vol1,di1vol1_rev,di2vol1_rev,di3vol1_rev);
            di1vol1 = single(di1vol1);
            di1vol1_rev = single(di1vol1_rev);
            di2vol1 = single(di2vol1);
            di2vol1_rev = single(di2vol1_rev);
            di3vol1 = single(di3vol1);
            di3vol1_rev = single(di3vol1_rev);
            vol_JA_reg = single(vol_JA_reg);

            dims_T1 = size(vol_T1_reg); 
            dims_T2 = size(vol_T2_reg); 
            if diff_flag
                dims_DTI = size(vol_FA_reg); 
                dims_RSI = size(vol_MF_reg);
            else
                dims_DTI = [];
                dims_RSI = [];
                M_dti = [];
            end
            reg_done = true;
            reg_new = ~reuse_warp;
        else
            error('atlas_dspace_%s has no muvols_wm, which the registration needs', atlas_id);
        end
        fprintf(1,'registration: %0.2f mins\n', toc(tReg)/60);
    catch ME
        [errs, first_ME] = block_err(errs, first_ME, 'reg', ME);
        for b = blk_names
            if blk_todo.(b{1})
                errs.(b{1}) = ['registration failed: ' ME.message];
            end
        end
    end
else
    fprintf(1,'***NothingToDo*** every output block is complete\n');
end

if reg_done
    % warp: the legacy .mat files of the registration, the warps and transforms, mask checksum, QC (corrvec last)
    if blk_todo.warp
        tBlk = tic;
        try
            if write_mat(fname_reg_corr)
                save(fname_reg_corr,'parvec_af', 'min_cost_af', 'corrvec', 'corrvec_old', ...
                                    'corr_nu_synth', 'corr_nu_af', 'corr_nu_reg', ...
                                    'dims_atl', 'M_atl', ...
                                    'M_reg_af2rb', 'M_reg_af', 'M_reg_rb', ...
                                    'M_reg_nu_af', 'M_reg_T1_nu', ...
                                    'M_nu', 'M_dti', ...
                                    'fracout_b0', 'fracout_T1', 'fracout_nu', ...
                                    'dims_T1', 'dims_T2', ...
                                    'dims_DTI', 'dims_RSI', '-v7.3');
            end

            % Save the resampling functions as text: a saved handle would also store copies of the arrays it uses (D_fwd, D_rev, atlas grid)
            volresfun_defs = struct( ...
                'volresfun_reg',    func2str(volresfun_reg), ...
                'volresfun_af',     func2str(volresfun_af), ...
                'volresfun_rb',     func2str(volresfun_rb), ...
                'volresfun_nu_reg', func2str(volresfun_nu_reg), ...
                'volresfun_nu_af',  func2str(volresfun_nu_af), ...
                'volresfun_nu_rb',  func2str(volresfun_nu_rb), ...
                'volresfun_reg2rb', func2str(volresfun_reg2rb), ...
                'volresfun_reg2af', func2str(volresfun_reg2af));

            if write_mat(fname_reg)
            save(fname_reg, 'parvec_af', 'di1vol1', 'di2vol1', 'di3vol1', ...
                            'di1vol1_rev', 'di2vol1_rev', 'di3vol1_rev', ...
                            'vol_jac', 'vol_jac_rev', 'vol_JA_reg', ...
                            'vol_bm_rb', 'vol_bm_af', 'vol_bm_reg', ...
                            'vol_wm_rb', 'vol_wm_af', 'vol_wm_reg', ... 
                            'vol_gm_rb', 'vol_gm_af', 'vol_gm_reg', ...
                            'vol_lv_rb', 'vol_lv_af', 'vol_lv_reg', ...
                            'vols_rb', 'vols_af', 'vols_reg', ...
                            'vol_nu_rb', 'vol_nu_af', 'vol_nu_reg', ...
                            'vol_T2_rb', 'vol_T2_af', 'vol_T2_reg', ...
                            'vol_T1_rb', 'vol_T1_af', 'vol_T1_reg', ...
                            'vol_b0_rb', 'vol_b0_af', 'vol_b0_reg', ...
                            'vol_FA_rb', 'vol_FA_af', 'vol_FA_reg', ...
                            'vol_MD_rb', 'vol_MD_af', 'vol_MD_reg', ...
                            'vol_LD_rb', 'vol_LD_af', 'vol_LD_reg', ...
                            'vol_TD_rb', 'vol_TD_af', 'vol_TD_reg', ...
                            'vol_T_reg', 'vol_E_reg', ...
                            'wvol', 'wvol_brain', ...
                            'vol_T2star_rb', 'vol_T2star_af', 'vol_T2star_reg', ...
                            'volresfun_defs', '-v7.3');  % Need to save sufficient info to enable resampling of _reg to _rb and _af spaces
            fprintf(1,'file %s written\n',fname_reg);
            end

            if save_vars
                % warp: full-grid forward warps and transforms, enough to warp tfMRI/DWI later
                % the forward warp in double, as the volumes were warped (D_fwd: dimensions 1 and 2 swapped)
                wv('warp', 'di1vol1', struct('measmat', D_fwd(:,:,:,2)));
                wv('warp', 'di2vol1', struct('measmat', D_fwd(:,:,:,1)));
                wv('warp', 'di3vol1', struct('measmat', D_fwd(:,:,:,3)));
                xfm = {'parvec_af', parvec_af; 'M_reg_af', M_reg_af; 'M_reg_rb', M_reg_rb; 'M_atl', M_atl; ...
                       'dims_atl', dims_atl; 'M_dti', M_dti; 'M_nu', M_nu; 'M_reg_nu_af', M_reg_nu_af; ...
                       'M_reg_nu_rb', M_reg_nu_rb};
                for k = 1:size(xfm,1)
                    wv('warp', strrep(xfm{k,1}, '_', ''), struct('measmat', xfm{k,2}));
                end
                wv('warp', 'volresfundefs', struct('volresfun_defs', volresfun_defs));
                % atlas mask fingerprint, checked by the concat and the output check
                wv('warp', 'maskchecksum', struct('measmat', reg_mask_checksum(ivec_mask)));
                % registration QC; corrvec last (marks this part complete)
                qc = {'corrvec_old', corrvec_old; 'fracout_b0', fracout_b0; 'fracout_T1', fracout_T1; ...
                      'fracout_nu', fracout_nu; 'M_reg_T1_nu', M_reg_T1_nu; 'min_cost_af', min_cost_af; ...
                      'corr_nu_synth', corr_nu_synth; 'corr_nu_af', corr_nu_af; 'corr_nu_reg', corr_nu_reg; ...
                      'corrvec', corrvec};
                for k = 1:size(qc,1)
                    wv('warp', strrep(qc{k,1}, '_', ''), struct('measmat', qc{k,2}));
                end
            end
            fprintf(1,'warp block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'warp', ME);
        end
    end

    % anat: masked to the atlas mask on the subsampled grid (wm last)
    if blk_todo.anat
        tBlk = tic;
        try
            if save_vars
                wv('anat', 'nu', mv(vol_nu_reg));
                if ~isempty(vol_T2_reg)
                    wv('anat', 't2', mv(vol_T2_reg));
                end
                wv('anat', 'ja', mv(vol_JA_reg));
                wv('anat', 'bm', mv(vol_bm_reg));
                wv('anat', 'gm', mv(vol_gm_reg));
                wv('anat', 'wm', mv(vol_wm_reg));
            end
            fprintf(1,'anat block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'anat', ME);
        end
    end

    % dwi: DTI, the synthesized nu (from the DTI, written to anat/), RSI (mf last)
    if blk_todo.dwi
        tBlk = tic;
        try
            if save_vars
                if diff_flag
                    wv('dwi', 'dtiFA', mv(vol_FA_reg));
                    wv('dwi', 'dtiMD', mv(vol_MD_reg));
                    wv('dwi', 'dtiLD', mv(vol_LD_reg));
                    wv('dwi', 'dtiTD', mv(vol_TD_reg));
                    wv('dwi', 'b0', mv(vol_b0_reg));
                    sz_T = size(vol_T_reg);
                    wv('dwi', 'dtiT', mv(reshape(vol_T_reg, [sz_T(1:3) prod(sz_T(4:end))]))); % 3x3 tensor as 9 frames
                    wv('dwi', 'dtiE', mv(vol_E_reg));
                    wv('dwi', 'vols', mv(vols_reg));
                end
            end

            if (any(strcmp(outfiles, 'all')) || any(strcmp(outfiles, 'synth')))
                if write_mat(fname_reg_synth)
                    save(fname_reg_synth,'vol_nu_synth_af', 'vol_nu_synth_reg', '-v7.3');
                end
                if save_vars && ~isempty(vol_nu_synth_reg)
                    wv('anat', 'desc-synth_nu', mv(vol_nu_synth_reg));
                end
            end

            if ~ssflag & (any(strcmp(outfiles, 'all')) || any(strcmp(outfiles, 'rsi'))) % Process RSI data, if it exists
              if write_mat(fname_reg_rsi) % RNI/RND/FNI maps warped for the .mat only; the per-variable files use calcRSI below
                if bids_input
                    fnames_rsi = cellfun(@(m) TractQuant_bids_file(dwi_dir, sprintf('*_rsi%s.nii.gz', m)), ...
                        {'RNI', 'RND', 'FNI'}, 'UniformOutput', false);
                else
                    rsi_maps = {'N0', 'ND', 'NIf'};
                    fnames_rsi = cell(size(rsi_maps));
                    for k = 1:numel(rsi_maps)
                        pattern = sprintf('*wmbc_RSI_minb2000_flex_res_hind_free_%s.mgz', rsi_maps{k});
                        flist = dir(fullfile(dirname_RSIcalc, pattern));
                        if isempty(flist)
                            error('No %s in %s', pattern, dirname_RSIcalc);
                        end
                        fnames_rsi{k} = fullfile(dirname_RSIcalc, flist(1).name);
                    end
                end
                vol_RNI = getfield(load_ctx(fnames_rsi{1}),'imgs'); % Why does this have two frames??
                vol_RNI_rb = single(volresfun_rb(vol_RNI(:,:,:,1)));
                vol_RNI_af = single(volresfun_af(vol_RNI(:,:,:,1)));
                vol_RNI_reg = volresfun_reg(vol_RNI(:,:,:,1),1);
                vol_RND = getfield(load_ctx(fnames_rsi{2}),'imgs'); % Why does this have two frames??
                vol_RND_rb = single(volresfun_rb(vol_RND(:,:,:,1)));
                vol_RND_af = single(volresfun_af(vol_RND(:,:,:,1)));
                vol_RND_reg = volresfun_reg(vol_RND(:,:,:,1),1);
                vol_FNI = getfield(load_ctx(fnames_rsi{3}),'imgs'); % Why does this have nly a single frame??
                vol_FNI_rb = single(volresfun_rb(vol_FNI(:,:,:,1)));
                vol_FNI_af = single(volresfun_af(vol_FNI(:,:,:,1)));
                vol_FNI_reg = volresfun_reg(vol_FNI(:,:,:,1),1);
                save(fname_reg_rsi, 'vol_RNI_rb', 'vol_RNI_af', 'vol_RNI_reg', ...
                                    'vol_RND_rb', 'vol_RND_af', 'vol_RND_reg', ...
                                    'vol_FNI_rb', 'vol_FNI_af', 'vol_FNI_reg', ...
                                    'vol_MF_rb', 'vol_MF_af', 'vol_MF_reg', '-v7.3');
                fprintf(1,'file %s written\n',fname_reg_rsi);
              end
                if save_vars && exist('vol_MF_reg', 'var') && ~isempty(vol_MF_reg)
                    % RSI measures from the registered MF volume, as concatData_parallel computes them
                    rsi_meas = {'RNI' 'RND' 'RNT' 'RT' 'RI' 'RD' 'RIF' 'RDF' 'HNI' 'HND' 'HNT' 'HT' 'HI' 'HD' 'HIF' 'HDF' 'FI' 'FNI'};
                    vol_meas = calcRSI(vol_MF_reg, rsi_meas, 'SH_order', SH_order_rsi, 'compname', compname_rsi);
                    for k = 1:numel(rsi_meas)
                        wv('dwi', ['rsi' rsi_meas{k}], mv(vol_meas{k}));
                    end
                    wv('dwi', 'mf', mv(vol_MF_reg)); % last (marks this part complete)
                end
            end
            fprintf(1,'dwi block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'dwi', ME);
        end
    end

    % surf: the ico vertices in atlas space (right white last)
    if blk_todo.surf
        tBlk = tic;
        try
            % Load in surfaces from fsico dir
            if (any(strcmp(outfiles, 'all')) || any(strcmp(outfiles, 'ico')))
                missingfsico = false;
                surfnamelist = {'pial' 'white'};
                hemistrings = {'lh', 'rh'};
                surfstructs_ras = cell(length(surfnamelist),2);
                surfstructs_lph = cell(length(surfnamelist),2);
                if bids_input % ico5 surfaces have vertices only; faces are the fsaverage5 ones
                    tmp = load(reg_support_file('REG_TractQuant', 'ico5_faces.mat'));
                    ico5_faces = tmp.faces;
                end
                for hemii = 1:2
                    hemi = hemistrings{hemii};
                    for surfi = 1:length(surfnamelist)
                        if bids_input
                            fname = TractQuant_bids_file(surf_dir, sprintf('*_hemi-%s_atlas-ico5_%s.mat', upper(hemi(1)), surfnamelist{surfi}), false);
                        else
                            fname = sprintf('%s/surf/%s.%s_avg',dirname_fsico,hemi,surfnamelist{surfi});
                        end
                        if ~isempty(fname) && exist(fname,'file')
                            if bids_input
                                tmp = load(fname);
                                surfstruct_ras = struct();
                                surfstruct_ras.vertices = double(reshape(tmp.coordmat, [], 3));
                                surfstruct_ras.faces = ico5_faces;
                                surfstruct_ras.nverts = size(surfstruct_ras.vertices, 1);
                                surfstruct_ras.nfaces = size(ico5_faces, 1);
                            else
                                surfstruct_ras = fs_read_surf(fname);
                            end
                            surfstructs_ras{surfi,hemii} = surfstruct_ras;
                            coords_ras = surfstruct_ras.vertices;
                            coords_ras = cat(2,coords_ras,repmat(1,[size(coords_ras,1),1]));
                            coords_lph = coords_ras*M_RAS_TO_LPH';
                            surfstruct_lph = surfstruct_ras;
                            surfstruct_lph.vertices = coords_lph(:,1:3);
                            surfstructs_lph{surfi,hemii} = surfstruct_lph;
                        else
                            fprintf(1,'Surface %s %s not found\n',hemi,surfnamelist{surfi});
                            missingfsico = true;
                        end
                    end
                end

                if missingfsico && bids_input % the analysis's ico5 surfaces are an input, not optional
                    error('ico5 surfaces missing in %s', surf_dir);
                end
                % Apply deformations to vertex coords
                if ~missingfsico
                    surfstructs_af = surfstructs_lph;
                    surfstructs_reg = surfstructs_lph;
                    for hemii = 1:2
                        for surfi = 1:length(surfnamelist)
                            surfstruct_lph = surfstructs_lph{surfi,hemii};
                            coords_lph = surfstruct_lph.vertices;
                            coords_lph = cat(2,coords_lph,repmat(1,[size(coords_lph,1),1]));
                            coords_af = coords_lph*inv(M_reg_af)';
                            surfstruct_af = surfstruct_lph;
                            surfstruct_af.vertices = coords_af(:,1:3);
                            voxcoords_af = coords_af*inv(muvols_T1_ctx.Mvxl2lph)';
                            di1vec_rev = interp3(di1vol1_rev,voxcoords_af(:,2),voxcoords_af(:,1),voxcoords_af(:,3));
                            di2vec_rev = interp3(di2vol1_rev,voxcoords_af(:,2),voxcoords_af(:,1),voxcoords_af(:,3));
                            di3vec_rev = interp3(di3vol1_rev,voxcoords_af(:,2),voxcoords_af(:,1),voxcoords_af(:,3));
                            voxcoords_reg = voxcoords_af;
                            voxcoords_reg(:,1) = voxcoords_reg(:,1) + di1vec_rev;
                            voxcoords_reg(:,2) = voxcoords_reg(:,2) + di2vec_rev;
                            voxcoords_reg(:,3) = voxcoords_reg(:,3) + di3vec_rev;
                            coords_reg = voxcoords_reg*muvols_T1_ctx.Mvxl2lph';
                            surfstruct_reg = surfstruct_af;
                            surfstruct_reg.vertices = coords_reg(:,1:3);
                            surfstructs_af{surfi,hemii} = surfstruct_af;
                            surfstructs_reg{surfi,hemii} = surfstruct_reg;
                        end
                    end
                    if write_mat(fname_reg_ico)
                        save(fname_reg_ico,'surfnamelist', 'hemistrings', 'surfstructs_lph', 'surfstructs_af', 'surfstructs_reg', '-v7.3');
                        fprintf(1,'file %s written\n',fname_reg_ico);
                    end
                    if save_vars % reg-space vertices; faces are the shared ico5 ones. Right white last (marks complete)
                        for hemii = 1:2
                            for surfi = 1:length(surfnamelist)
                                reg_write_var(fname_var('anat', sprintf('hemi-%s_%s_desc-%s_vertices', upper(hemistrings{hemii}(1)), al, surfnamelist{surfi})), ...
                                    struct('measmat', single(surfstructs_reg{surfi,hemii}.vertices)), write_force);
                            end
                        end
                    end
                end
            end
            fprintf(1,'surf block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'surf', ME);
        end
    end

    % the volumes are written; the ROI blocks need only the resampling functions (which hold their
    %   own copies of the warps) and the label volumes
    clear('-regexp', '^vol_\w+_(rb|af|reg)$', '^vols_(rb|af|reg)$', '^muvols', '^tmp', '^di[123]vol1', ...
        '^D_(fwd|rev)$', '^vol_(jac|jac_rev|T|V|E|FA|b0|MD|LD|TD|T1|nu|MF|MF_full|meas|bm|w0_tmp)$', ...
        '^vol_\w+_inbound$', '^w?vol(_brain|_nonlinreg)?$', '^binvol_brain$', '^vols_corr$', ...
        '^atlas_dspace$', '^DTcalc$', '^surfstructs_', '^vol_(T1|nu|T2|bm|wm|gm|lv)_ctx$', ...
        '^vol_tmp_ctx$', '^wvol_T1_ctx$', '^vol_MD_(af|reg)_log$', '^vol_T1_(af2|rb2)$', '^vol_af$', ...
        '^vol_nu_rb_rev$', '^vol_nu_reg_ctx$', '^moving_res_ctx$', '^vol_(RNI|RND|FNI)$', '^vol_T2star', ...
        '^regStruct_nu_to_muvols$');

    % fiber: fiber tract labels resampled into atlas space
    if blk_todo.fiber
        tBlk = tic;
        try
            % Resample fibertract labels into dMRI space
            filist_fibers = [101:110 115:123 133:138 141:150 1014 1024 2000:2004];
            vols_fiber_rb_sparse = cell(1,length(filist_fibers));
            vols_fiber_af_sparse = cell(1,length(filist_fibers));
            vols_fiber_reg_sparse = cell(1,length(filist_fibers));
            if bids_input % one 4D file, frames listed by FiberNumbers in its JSON
                fname_fibers = TractQuant_bids_file(dwi_dir, '*_atlas-at_probseg.nii.gz', false);
                fiber_numbers = [];
                if ~isempty(fname_fibers)
                    vol_fibers = niftiread(fname_fibers);
                    fiber_info = jsondecode(fileread(strrep(fname_fibers, '.nii.gz', '.json')));
                    fiber_numbers = fiber_info.FiberNumbers;
                end
            end
            for fii = 1:length(filist_fibers)
                fi = filist_fibers(fii);
                vol_tmp = [];
                if bids_input
                    k = find(fiber_numbers == fi);
                    if ~isempty(k)
                        vol_tmp = vol_fibers(:,:,:,k);
                    end
                else
                    flist = dir(sprintf('%s/fiber_maps/fiber_%d_prob_countatlas*pthresh*.mat',dirname_AtlasTrack,fi));
                    flist = {flist.name};
                    if ~isempty(flist)
                        vol_tmp = mmil_load_sparse(sprintf('%s/fiber_maps/%s',dirname_AtlasTrack,flist{1}));
                    end
                end
                if ~isempty(vol_tmp)
                    vol_tmp = vol_tmp>0; % Binarize volumes, to be consistent with Don's conventions
                    if keep_rbaf
                        vol_tmp_rb = single(volresfun_rb(vol_tmp));
                        vol_tmp_af = single(volresfun_af(vol_tmp));
                    end
                    vol_tmp_reg = volresfun_reg(vol_tmp,1); % Linear interpolation of label field; Set missing values to zero
                    vol_tmp_reg(~isfinite(vol_tmp_reg)) = 0;
                    if keep_rbaf
                        vols_fiber_rb_sparse{fii} = mat2sparse(vol_tmp_rb);
                        vols_fiber_af_sparse{fii} = mat2sparse(vol_tmp_af);
                    end
                    vols_fiber_reg_sparse{fii} = mat2sparse(vol_tmp_reg);
                end
            end
            if save_vars && ~fiber_missing
                wv('dwi', 'desc-fiber_roi', reg_sparse_csr(vols_fiber_reg_sparse, filist_fibers));
            end
            fprintf(1,'fiber block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'fiber', ME);
        end
        clear vol_fibers
        if ~keep_rbaf
            clear vols_fiber_reg_sparse
        end
    end

    % aseg labels resampled into atlas space
    if blk_todo.aseg
        tBlk = tic;
        try
            % Resample aseg labels into dMRI space
            [vol_aseg M_aseg] = ctx_ctx2mgh(vol_aseg_ctx);
            filist_aseg = [1:999];
            vols_aseg_rb_sparse = cell(1,length(filist_aseg));
            vols_aseg_af_sparse = cell(1,length(filist_aseg));
            vols_aseg_reg_sparse = cell(1,length(filist_aseg));
            for fii = 1:length(filist_aseg)
                fi = filist_aseg(fii);
                ivec = find(vol_aseg==fi);
                if length(ivec)>0
                    fprintf(1,'fii=%d/%d fi=%d (%s)\n',fii,length(filist_aseg),fi,datestr(now));
                    vol_tmp = single(vol_aseg==fi);
                    if keep_rbaf
                        vol_tmp_rb = volresfun_nu_rb(vol_tmp);
                        vol_tmp_af = volresfun_nu_af(vol_tmp);
                    end
                    vol_tmp_reg = volresfun_nu_reg(vol_tmp,1); % Linear interpolation of label field
                    if keep_rbaf
                        vols_aseg_rb_sparse{fii} = mat2sparse(vol_tmp_rb);
                        vols_aseg_af_sparse{fii} = mat2sparse(vol_tmp_af);
                    end
                    vols_aseg_reg_sparse{fii} = mat2sparse(vol_tmp_reg);
                end
            end
            if save_vars
                wv('anat', 'desc-aseg_roi', reg_sparse_csr(vols_aseg_reg_sparse, filist_aseg));
            end
            fprintf(1,'aseg block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'aseg', ME);
        end
        clear vol_aseg
        if ~keep_rbaf
            clear vols_aseg_reg_sparse
        end
    end

    % aparc+aseg labels resampled into atlas space
    if blk_todo.aparcaseg
        tBlk = tic;
        try
            % Resample aparc+aseg labels into dMRI space
            [vol_aparcaseg M_aparcaseg] = ctx_ctx2mgh(vol_aparcaseg_ctx);
            filist_aparcaseg = [1:2999];
            vols_aparcaseg_rb_sparse = cell(1,length(filist_aparcaseg));
            vols_aparcaseg_af_sparse = cell(1,length(filist_aparcaseg));
            vols_aparcaseg_reg_sparse = cell(1,length(filist_aparcaseg));
            for fii = 1:length(filist_aparcaseg)
                fi = filist_aparcaseg(fii);
                ivec = find(vol_aparcaseg==fi);
                if length(ivec)>0
                    fprintf(1,'fii=%d/%d fi=%d (%s)\n',fii,length(filist_aparcaseg),fi,datestr(now));
                    vol_tmp = single(vol_aparcaseg==fi);
                    if keep_rbaf
                        vol_tmp_rb = volresfun_nu_rb(vol_tmp);
                        vol_tmp_af = volresfun_nu_af(vol_tmp);
                    end
                    vol_tmp_reg = volresfun_nu_reg(vol_tmp,1); % Linear interpolation of label field
                    if keep_rbaf
                        vols_aparcaseg_rb_sparse{fii} = mat2sparse(vol_tmp_rb);
                        vols_aparcaseg_af_sparse{fii} = mat2sparse(vol_tmp_af);
                    end
                    vols_aparcaseg_reg_sparse{fii} = mat2sparse(vol_tmp_reg);
                end
            end
            if save_vars
                wv('anat', 'desc-aparcaseg_roi', reg_sparse_csr(vols_aparcaseg_reg_sparse, filist_aparcaseg));
            end
            fprintf(1,'aparcaseg block: %0.2f mins\n', toc(tBlk)/60);
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'aparcaseg', ME);
        end
        clear vol_aparcaseg
        if ~keep_rbaf
            clear vols_aparcaseg_reg_sparse
        end
    end

    % the legacy labels .mat: the three label sets above, with wmparc; not from a failed ROI block's partial data
    if keep_rbaf && blk_on.fiber && ~(isempty(errs.fiber) && isempty(errs.aseg) && isempty(errs.aparcaseg))
        errs.labels_mat = 'not written: a ROI block failed';
    elseif keep_rbaf && blk_on.fiber
        try
            if write_mat(fname_reg_labels) % wmparc labels go to the .mat only
              % Resample wmparc labels into dMRI space
              [vol_wmparc M_wmparc] = ctx_ctx2mgh(vol_wmparc_ctx);
              filist_wmparc = [1:5002];
              vols_wmparc_rb_sparse = cell(1,length(filist_wmparc));
              vols_wmparc_af_sparse = cell(1,length(filist_wmparc));
              vols_wmparc_reg_sparse = cell(1,length(filist_wmparc));
              for fii = 1:length(filist_wmparc)
                  fi = filist_wmparc(fii);
                  ivec = find(vol_wmparc==fi);
                  if length(ivec)>0
                      fprintf(1,'fii=%d/%d fi=%d (%s)\n',fii,length(filist_wmparc),fi,datestr(now));
                      vol_tmp = single(vol_wmparc==fi);
                      vol_tmp_rb = volresfun_nu_rb(vol_tmp);
                      vol_tmp_af = volresfun_nu_af(vol_tmp);
                      vol_tmp_reg = volresfun_nu_reg(vol_tmp,1); % Linear interpolation of label field
                      vols_wmparc_rb_sparse{fii} = mat2sparse(vol_tmp_rb);
                      vols_wmparc_af_sparse{fii} = mat2sparse(vol_tmp_af);
                      vols_wmparc_reg_sparse{fii} = mat2sparse(vol_tmp_reg);
                  end
              end

              save(fname_reg_labels,'filist_fibers', 'vols_fiber_rb_sparse', 'vols_fiber_af_sparse', 'vols_fiber_reg_sparse', ...
                                    'filist_aseg', 'vols_aseg_rb_sparse', 'vols_aseg_af_sparse', 'vols_aseg_reg_sparse', ...
                                    'filist_aparcaseg', 'vols_aparcaseg_rb_sparse', 'vols_aparcaseg_af_sparse', 'vols_aparcaseg_reg_sparse', ...
                                    'filist_wmparc', 'vols_wmparc_rb_sparse', 'vols_wmparc_af_sparse', 'vols_wmparc_reg_sparse', '-v7.3');

              fprintf(1,'file %s written\n',fname_reg_labels);
            end
        catch ME
            [errs, first_ME] = block_err(errs, first_ME, 'labels_mat', ME);
        end
    end
end

% tfMRI, then DWI, from the warp files; also run when the registration outputs already existed (not after a
%   failed registration or warp block)
if isempty(errs.reg) && isempty(errs.warp)
    if tfmri_flag
        if isempty(dirname_fmri)
            fprintf(1,'tfmri_flag set but no dirname_fmri: tfMRI not warped\n');
        else
            try
                applyTractQuant_tfmri(dirname_fmri, dirname_fs, dirname_out, dirname_atlas, dirname_out, ...
                    'atlas_id', atlas_id, 'force', force, 'save_mat', save_mat, 'save_vars', save_vars, ...
                    tfmri_opts{:});
            catch ME
                [errs, first_ME] = block_err(errs, first_ME, 'tfmri', ME);
            end
        end
    end
    if dwi_flag
        if isempty(dirname_dwi)
            fprintf(1,'dwi_flag set but no dirname_dwi: DWI not warped\n');
        else
            try
                applyTractQuant_dwi(dirname_dwi, dirname_reg, dirname_atlas, dirname_reg, ...
                    'atlas_id', atlas_id, 'force', force, 'output_org', output_org, 'save_mat', save_mat, ...
                    'save_vars', save_vars, dwi_opts{:});
            catch ME
                [errs, first_ME] = block_err(errs, first_ME, 'dwiseries', ME);
            end
        end
    end
else
    if tfmri_flag
        errs.tfmri = 'not run: registration or warp block failed';
    end
    if dwi_flag
        errs.dwiseries = 'not run: registration or warp block failed';
    end
end

written = struct();
for b = blk_names
    written.(b{1}) = reg_done && blk_todo.(b{1});
end

timeTaken = toc(tOverall);
PrintMemoryUsage
if isempty(first_ME)
    fprintf(1,'***Done*** %s (%0.2f mins)\n', datestr(now), timeTaken/60);
else
    fprintf(1,'***Failed*** %s (%0.2f mins)\n', datestr(now), timeTaken/60);
    if nargout == 0
        rethrow(first_ME);
    end
end

end

function [errs, first_ME] = block_err(errs, first_ME, name, ME)
% A block's error: printed, its message in errs.(name), the first error kept to rethrow.
% A resource error (out of memory, I/O) is rethrown at once.
if cmig_is_resource_error(ME)
    rethrow(ME);
end
fprintf(1,'***Failed*** %s: %s\n', name, ME.message);
PrintErrorStruct(ME);
errs.(name) = ME.message;
if isempty(first_ME)
    first_ME = ME;
end
end

function vol_ctx = load_ctx(fname)
% Load a .nii/.nii.gz or .mgz/.mgh volume as a ctx struct.
if endsWith(fname, {'.nii', '.nii.gz'})
    [vol, M] = niftiread_amd(fname);
    vol_ctx = ctx_mgh2ctx(single(vol), M);
else
    vol_ctx = QD_ctx_load_mgh(fname);
end
end 



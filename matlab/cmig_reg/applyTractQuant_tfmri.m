function notes = applyTractQuant_tfmri(dirname_fmri, dirname_fsurf, dirname_tractquant, dirname_atlas, dirname_out, varargin)
	% notes: one message per task with nothing to warp (NIfTI inputs), e.g. no SST betas (no runs selected)
	% get constrasts and conditions
    % based on MMPS function abcd_reg2mni_taskBOLD.m

    p = inputParser;
	addParameter(p, 'tasknames', {'MID','SST','nBack'});
	addParameter(p, 'infix_fmri', 'corr_resBOLD');
	addParameter(p, 'orient', 'RAS');
	addParameter(p, 'stats', {'beta','sem'}, @(x) iscellstr(x) && all(ismember(x, {'beta','sem'})));
	addParameter(p, 'analysis_outfix', 'analysis');
	addParameter(p, 'concat_flag', 'both', @(x) ismember(x, {'ind', 'concat', 'both'}));
                  % options is 'ind' for individual scans, 'concat' for concatenated scans, 
                  % 'both' for both individual and concatenated
	addParameter(p, 'atlas_id', 'ABCD3_cor10');
	addParameter(p, 'force', true);
	addParameter(p, 'func_proc_dir', ''); % NIfTI inputs: root of <sub>/<ses>/func with the *_bold.json
	addParameter(p, 'save_mat', true);   % write DT_reg_<atlas_id>_tfmri.mat
	addParameter(p, 'save_vars', true);  % write one MAT v7.3 file per map in <dirname_out>/func (NIfTI inputs, dirname_out .../sub-X/ses-Y)

	parse(p, varargin{:})
	notes = {};
	tasknames = p.Results.tasknames;
	infix_fmri = p.Results.infix_fmri;
	orient = p.Results.orient;
	stats = p.Results.stats;
	analysis_outfix = p.Results.analysis_outfix; % does this need to be an option?
	concat_flag = p.Results.concat_flag; 
	atlas_id = p.Results.atlas_id; 
	force = p.Results.force; 
	func_proc_dir = p.Results.func_proc_dir;
	save_mat = p.Results.save_mat;
	save_vars = p.Results.save_vars;

    if ~iscell(stats)
        stats = {stats};
    end

	% NIfTI inputs when dirname_fmri is <root>/sub-X/ses-Y; MMPS inputs when it is a BOLDPROC container
	dirname_fmri = regexprep(dirname_fmri, '[\\/]+$', '');
	[parent, ses] = fileparts(dirname_fmri);
	[~, sub] = fileparts(parent);
	bids_input = startsWith(sub, 'sub-') && startsWith(ses, 'ses-');
	if bids_input
		if isempty(func_proc_dir)
			error('NIfTI inputs need func_proc_dir');
		end
		func_dir = fullfile(dirname_fmri, 'func');
		func_proc = fullfile(func_proc_dir, sub, ses, 'func');
	end

	% per-variable outputs: <dirname_out>/func/<sub>_<ses>_task-<t>[_run-<NN>]_atlas-<label>_desc-<cond>_<stat>.mat
	[parent_out, ses_out] = fileparts(regexprep(dirname_out, '[\\/]+$', ''));
	[~, sub_out] = fileparts(parent_out);
	if save_vars && ~(bids_input && startsWith(sub_out, 'sub-') && startsWith(ses_out, 'ses-'))
		fprintf('%s: per-variable files need NIfTI inputs and dirname_out .../sub-X/ses-Y; not written\n', mfilename);
		save_vars = false;
	end
	atlas_label = lower(strtok(atlas_id, '_')); % atlas entity of the per-variable file names
	fname_var = @(name) fullfile(dirname_out, 'func', sprintf('%s_%s_%s.mat', sub_out, ses_out, name));

	fname_out = sprintf('%s/DT_reg_%s_tfmri.mat', dirname_out, atlas_id); 
	
	% the .mat holds every task's maps: a call adds the maps of its tasks that are missing
	%   (force: replaces them) and keeps the other tasks'. It is removed first only when
	%   force is set and it holds no other task
	fname_out_check = dir(fname_out);
	if save_mat && ~isempty(fname_out_check) && fname_out_check.bytes < 1
		delete(fname_out);
	end
	mat_vars = {};
	if save_mat && exist(fname_out, 'file')
		mat_vars = setdiff(who('-file', fname_out), {'dof'});
	end
	mat_tasks = unique(strtok(mat_vars, '_'));
	tasks_mat = {};
	if save_mat
		tasks_mat = tasknames(force | ~ismember(tasknames, mat_tasks));
	end
	do_mat = ~isempty(tasks_mat);
	if do_mat || save_vars
		if force && do_mat && exist(fname_out, 'file') && isempty(setdiff(mat_tasks, tasknames))
			delete(fname_out);
		end
		fprintf('Applying TractQuant warps to fMRI data %s\n', datestr(now));
		% load RegInfo, fmri to T1 (NIfTI inputs: per run, from the BOLD sidecars)
		if ~bids_input
			fprintf('Loading BOLD RegInfo %s\n', datestr(now));
			[RegInfo_fmri, fname_reg_fmri, errcode_fmri] = BOLD_MMIL_Load_RegInfo(dirname_fmri, 'infix', infix_fmri);
		end

		% load tractquant warps: TractQuant_reg's warp files (warp/), the forward warp and the nu affine its anat
		%   maps were warped with
		fprintf('Loading TractQuant warps %s\n', datestr(now));
		[parent_tq, ses_tq] = fileparts(regexprep(dirname_tractquant, '[\\/]+$', ''));
		[~, sub_tq] = fileparts(parent_tq);
		fname_warp = @(name) fullfile(dirname_tractquant, 'warp', sprintf('%s_%s_atlas-%s_%s.mat', sub_tq, ses_tq, atlas_label, name));
		tractquant = struct();
		for v = {'di1vol1', 'di2vol1', 'di3vol1', 'Mregnuaf', 'Matl', 'dimsatl', 'maskchecksum'}
			if ~exist(fname_warp(v{1}), 'file')
				error('%s not found: the tfMRI warp needs TractQuant_reg''s warp files', fname_warp(v{1}));
			end
			tmp = load(fname_warp(v{1}));
			tractquant.(v{1}) = tmp.measmat;
		end
		D_fwd = cat(4,tractquant.di2vol1, tractquant.di1vol1, tractquant.di3vol1); 
		M_reg_nu_af = tractquant.Mregnuaf; 
		method = 'linear';
		
		% load nu in freesurfer space
		fprintf('Loading nu.mgz %s\n', datestr(now));
		fname_nu = sprintf('%s/mri/nu.mgz',dirname_fsurf);
		vol_nu_ctx = QD_ctx_load_mgh(fname_nu);	
		
		% the atlas grid: volwarp_fwd reads only its size and affine, saved with the warp
		muvols_T1_ctx = ctx_mgh2ctx(zeros(tractquant.dimsatl, 'single'), tractquant.Matl);
		% the atlas mask, read alone (.h5 or MAT v7.3 .mat, as TractQuant_reg), and checked against the warp's
		fname_atlas = sprintf('%s/atlas_dspace_%s.h5', dirname_atlas, atlas_id);
		if exist(fname_atlas, 'file')
			fprintf('Loading the atlas mask %s %s\n', fname_atlas, datestr(now));
			vol_mask_aseg = load_h5(fname_atlas, 'atlas_dspace/vol_mask_aseg');
		else
			fname_atlas = strrep(fname_atlas, '.h5', '.mat');
			fprintf('Loading the atlas mask %s %s\n', fname_atlas, datestr(now));
			vol_mask_aseg = h5read(fname_atlas, '/atlas_dspace/vol_mask_aseg');
		end
		ivec_mask = find(subsample_volume(vol_mask_aseg) >= 0.5);
		if ~strcmp(reg_mask_checksum(ivec_mask), tractquant.maskchecksum)
			error('the atlas mask of %s is not the one the warp was made with', fname_atlas);
		end

		% set up output directory
		if ~exist(dirname_out, 'dir')
			mkdir(dirname_out);
		end 
		%if exist(fname_out, 'file') & force 
		%	system(sprintf('rm -rf %s', fname_out));
		%end 
		
		% degrees of freedom for all tasks/runs (single source of truth)
		if bids_input
			dof = get_dof_tfmri_bids(func_dir, tasknames);
		else
			dof = get_dof_tfmri(dirname_fmri, 'tasknames', tasknames, ...
			                    'infix_fmri', infix_fmri, ...
			                    'analysis_outfix', analysis_outfix, ...
			                    'concat_flag', concat_flag);
		end

		% force overwrites file by file and the files are skipped when they exist: the tasks' files go
		%   first, so an interrupted run leaves no older map among the new ones
		if force && save_vars
			for j = 1:length(tasknames)
				f = dir(fname_var(sprintf('task-%s_*atlas-%s_*', lower(tasknames{j}), atlas_label)));
				for k = 1:numel(f)
					delete(fullfile(f(k).folder, f(k).name));
				end
			end
		end

		% register tasks
		ntasks = length(tasknames);
		fprintf('Processing %d tasks %s\n', ntasks, datestr(now));
		for j=1:ntasks
			taskname = tasknames{j};
			% warp one map to reg space unless every requested output of it exists
			do_mat_task = ismember(taskname, tasks_mat);
			warp_out = @(vol_ctx, M_T1_to_BOLD, fldname, varname) warp_and_save(vol_ctx, M_T1_to_BOLD, vol_nu_ctx, muvols_T1_ctx, M_reg_nu_af, D_fwd, ...
				fldname, fname_out, do_mat_task, save_vars, fname_var(varname), ivec_mask, force);
			% get condition and contrast names
			switch taskname
				case 'MID'
					[stim_labels, conds_contrast] = abcd_set_contrasts_mid(1);
				case 'SST'
					[stim_labels, conds_contrast] = abcd_set_contrasts_sst(1);
					% cgvfx is the cg condition itself (as cmig_analyze_bids_func drops it); NIfTI
					%   inputs only, since the MMPS path indexes the 3dDeconv volumes by position
					if bids_input
						conds_contrast(strcmp({conds_contrast.name}, 'cgvfx')) = [];
					end
				case 'nBack'
					[stim_labels, conds_contrast] = abcd_set_contrasts_nback(1);
			end
			nstims = length(stim_labels);
			ncontrasts = length(conds_contrast);
			contrast_names = {conds_contrast.name};
			stims_contrasts = {stim_labels{:} contrast_names{:}};
			nstims_contrasts = length(stims_contrasts);
			if bids_input
				t = lower(taskname);
				% nback's cue condition: c in abcd_set_contrasts_nback, cue in the analysis maps (earlier c) and in these outputs
				if strcmp(taskname, 'nBack')
					stims_contrasts(strcmp(stims_contrasts, 'c')) = {'cue'};
				end
				% func analysis names: task-<t>[_run-<NN>]_desc-<cond> (cmig_pipeline_dev 95cc416 on),
				% earlier task-<t>_cond-<cond>[_run-<NN>]
				flist = dir(fullfile(func_dir, sprintf('*_task-%s_run-*_desc-*_beta.nii.gz', t)));
				pat_run = '*_task-%s_run-%s_desc-%s_%s.nii.gz';   % task, run, cond, stat
				pat_all = '*_task-%s_desc-%s_%s.nii.gz';          % task, cond, stat
				if isempty(flist)
					flist = dir(fullfile(func_dir, sprintf('*_task-%s_cond-*_run-*_beta.nii.gz', t)));
					pat_run = '*_task-%1$s_cond-%3$s_run-%2$s_%4$s.nii.gz';
					pat_all = '*_task-%s_cond-%s_%s.nii.gz';
				end
				runs = unique(regexprep({flist.name}, '.*_run-(\d+)_.*', '$1'));
				if isempty(runs)
					warning('%s: No %s betas found in %s\n', mfilename, taskname, func_dir);
					note = sprintf('no %s betas', taskname);
					if no_runs_selected(func_dir, t)
						note = [note ' (no runs selected)'];
					end
					notes{end+1} = note;
					continue;
				end
				% BOLD->T1 matrix of each run, from its sidecar
				M_runs = cell(size(runs));
				for r = 1:numel(runs)
					% current pipeline naming (desc-preproc), else the older one
					fname_json = TractQuant_bids_file(func_proc, sprintf('*_task-%s_run-%s_desc-preproc_bold.json', t, runs{r}), false);
					if isempty(fname_json)
						fname_json = TractQuant_bids_file(func_proc, sprintf('*_task-%s_run-%s_bold.json', t, runs{r}));
					end
					info = jsondecode(fileread(fname_json));
					M_runs{r} = info.RegistrationMatrixT1w;
				end
				% individual runs
				if ismember(concat_flag, {'ind', 'both'})
					for r = 1:numel(runs)
						nrun = num2str(str2double(runs{r}));
						for i = 1:nstims_contrasts
							for s = 1:length(stats)
								fname_in = find_cond_map(func_dir, @(c) sprintf(pat_run, t, runs{r}, c, stats{s}), stims_contrasts{i});
								if isempty(fname_in)
									fprintf('%s: WARNING: no %s %s run %s %s in %s\n', mfilename, taskname, stims_contrasts{i}, runs{r}, stats{s}, func_dir);
									continue;
								end
								[vol_tmp, M] = niftiread_amd(fname_in);
								fldname = sprintf('%s_%s_%s_%s_reg', taskname, nrun, stims_contrasts{i}, stats{s});
								warp_out(ctx_mgh2ctx(double(vol_tmp), M), M_runs{r}, fldname, sprintf('task-%s_run-%s_atlas-%s_desc-%s_%s', t, runs{r}, atlas_label, stims_contrasts{i}, stats{s}));
							end
						end
					end
				end
				% concatenated runs (one GLM on all runs; a copy of the run for one-run sessions)
				if ismember(concat_flag, {'concat', 'both'})
					for r = 2:numel(runs)
						if ~isequal(M_runs{r}, M_runs{1})
							error('%s: RegistrationMatrixT1w of %s run-%s differs from run-%s', mfilename, taskname, runs{r}, runs{1});
						end
					end
					for i = 1:nstims_contrasts
						for s = 1:length(stats)
							fname_in = find_cond_map(func_dir, @(c) sprintf(pat_all, t, c, stats{s}), stims_contrasts{i});
							if isempty(fname_in)
								fprintf('%s: WARNING: no %s %s %s in %s\n', mfilename, taskname, stims_contrasts{i}, stats{s}, func_dir);
								continue;
							end
							[vol_tmp, M] = niftiread_amd(fname_in);
							fldname = sprintf('%s_%s_%s_reg', taskname, stims_contrasts{i}, stats{s});
							warp_out(ctx_mgh2ctx(double(vol_tmp), M), M_runs{1}, fldname, sprintf('task-%s_atlas-%s_desc-%s_%s', t, atlas_label, stims_contrasts{i}, stats{s}));
						end
					end
				end
				continue;
			end
			% find analysis subdirectories in proc_bold container
			switch concat_flag
				case 'ind'
					dirname_analysis = sprintf('%s/taskBOLD_%s_scan_*_%s_%s', dirname_fmri, taskname, infix_fmri, analysis_outfix);
				case 'concat'
					dirname_analysis = sprintf('%s/taskBOLD_%s_scans_*_%s_%s', dirname_fmri, taskname, infix_fmri, analysis_outfix);
				case 'both' 
					dirname_analysis = sprintf('%s/taskBOLD_%s_scan*_%s_%s', dirname_fmri, taskname, infix_fmri, analysis_outfix);
			end
			% get analysis directories 
			dlist_analysis = dir(dirname_analysis);
			ndirs = length(dlist_analysis);
			if ndirs == 0
				warning('%s: No %s analysis directories found in %s\n', mfilename, taskname, dirname_fmri);
				continue;
			else
				fprintf('Found %d %s analysis directories in %s\n', ndirs, taskname, dirname_fmri);
				for k=1:ndirs
					taskdir = dlist_analysis(k).name;
					fprintf('Processing %s/%s %s\n', dlist_analysis(k).folder, taskdir, datestr(now));
					% get scans of each run 
					nrun = extractBetween(taskdir, 'run_', sprintf('_%s', infix_fmri));
					flist = dir(sprintf('%s/%s/taskBOLD_%s_scan*_%s_3dDeconv.mgz', dirname_fmri,taskdir,taskname,infix_fmri));
					if isempty(flist)
						fprintf('%s: WARNING: no 3dDeconv results files in %s\n', mfilename,taskdir);
						continue;
					elseif length(flist)>1
						fprintf('%s: WARNING: multiple 3dDeconv results files in %s\n', mfilename,taskdir);
						flist = flist(1);
					end
					fname_in = sprintf('%s/%s/%s',dirname_fmri,taskdir,flist.name);

                    % stat vol
					vol = []; 
					% split deconv results
					for i=1:nstims_contrasts
						cname = stims_contrasts{i};
						% resample to T1 space 
						for t=1:length(stats)
							if strcmp(stats{t}, 'beta')
								ii = 1;
							else 
								ii= 2;
								%ii2= 2;
							end 
							[vol, M, mrp, volsz] = fs_load_mgh(fname_in);
							%ind_coef = [2:2:2*nstims_contrasts];
                            ind_coef = 1 + [1:2:2*nstims_contrasts] + (ii-1);
							vol_tmp = vol(:,:,:,ind_coef(i));
							vol_tmp_ctx = ctx_mgh2ctx(vol_tmp, M);
							fldname = sprintf('%s_%s_%s_%s_reg', taskname, nrun{:}, cname, stats{t}); % BE CAREFUL WITH THE STATS 
							warp_out(vol_tmp_ctx, RegInfo_fmri.M_T1_to_T2, fldname, '');
						end
					end
				end
			end 
		end
        if do_mat && exist(fname_out, 'file') % merge into the dof of the tasks already in the .mat
            dof_new = dof;
            dof = struct();
            if ismember('dof', who('-file', fname_out))
                tmp = load(fname_out, 'dof');
                dof = tmp.dof;
            end
            for j = 1:numel(tasks_mat)
                if isfield(dof_new, tasks_mat{j})
                    dof.(tasks_mat{j}) = dof_new.(tasks_mat{j});
                elseif isfield(dof, tasks_mat{j})
                    dof = rmfield(dof, tasks_mat{j});
                end
            end
            save(fname_out, 'dof', '-append');
            dof = dof_new;
        end
        if save_vars % dof per task and run (dof.(TASK).r0N, BIDS run N) and for the combined runs (.all)
            for j = 1:numel(tasknames)
                if ~isfield(dof, tasknames{j}), continue; end
                fn = fieldnames(dof.(tasknames{j}));
                for k = 1:numel(fn)
                    if strcmp(fn{k}, 'all')
                        name = sprintf('task-%s_atlas-%s_dof', lower(tasknames{j}), atlas_label);
                    else
                        name = sprintf('task-%s_run-%02d_atlas-%s_dof', lower(tasknames{j}), str2double(fn{k}(2:end)), atlas_label);
                    end
                    reg_write_var(fname_var(name), struct('measmat', dof.(tasknames{j}).(fn{k})), force);
                end
            end
        end
	else 
		fprintf('%s exists. Moving on\n', fname_out); 
	end 
end

function warp_and_save(vol_ctx, M_T1_to_BOLD, vol_nu_ctx, muvols_T1_ctx, M_reg_nu_af, D_fwd, fldname, fname_out, do_mat, save_vars, fname_var, ivec_mask, force)
% Resample a BOLD-space volume to nu (T1) space and apply the TractQuant warp to reg space.
% do_mat: append to fname_out as variable fldname; save_vars: write the masked map to fname_var
% (skipped when it exists and force is false). Nothing is warped when neither is needed.
	write_var = save_vars && ~isempty(fname_var) && (force || ~exist(fname_var, 'file'));
	if ~do_mat && ~write_var, return; end
	vol_nu_af = vol_resample_amd(vol_ctx, vol_nu_ctx, M_T1_to_BOLD);
	vol_reg = ctx_ctx2mgh(volwarp_fwd(vol_nu_af, muvols_T1_ctx, M_reg_nu_af, D_fwd, 1));
	if do_mat
		S.(fldname) = vol_reg;
		if ~exist(fname_out, 'file')
			save(fname_out, '-struct', 'S', '-v7.3');
		else
			save(fname_out, '-struct', 'S', '-append');
		end
		fprintf('Saved %s to %s %s\n', fldname, fname_out, datestr(now));
	end
	if write_var
		reg_write_var(fname_var, struct('measmat', reg_mask_vector(vol_reg, ivec_mask)), force);
		fprintf('Saved %s %s\n', fname_var, datestr(now));
	end
end

function fname = find_cond_map(func_dir, make_pattern, cond)
% The analysis map make_pattern(cond) in func_dir, '' if none; cue is also looked for under its earlier name, c
	fname = TractQuant_bids_file(func_dir, make_pattern(cond), false);
	if isempty(fname) && strcmp(cond, 'cue')
		fname = TractQuant_bids_file(func_dir, make_pattern('c'), false);
	end
end

function tf = no_runs_selected(func_dir, t)
% True if task t's run selection (*_task-<t>_desc-select_runs.tsv) excludes every run (select_indicator 0)
	tf = false;
	fname = TractQuant_bids_file(func_dir, sprintf('*_task-%s_desc-select_runs.tsv', t), false);
	if isempty(fname)
		return
	end
	lines = splitlines(strtrim(fileread(fname)));
	col = find(endsWith(strsplit(lines{1}, sprintf('\t')), 'select_indicator'), 1);
	if isempty(col) || numel(lines) < 2
		return
	end
	for i = 2:numel(lines)
		fields = strsplit(lines{i}, sprintf('\t'));
		if numel(fields) < col || ~strcmp(fields{col}, '0')
			return
		end
	end
	tf = true;
end

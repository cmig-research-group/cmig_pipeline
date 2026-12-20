function [vol_reg vol_af vol_rb] = applyTractQuant_vol(vol, M_vol, dirname_tractquant, dirname_atlas, varargin)
	% get constrasts and conditions
	p = inputParser;
	addParameter(p, 'orient', 'RAS');
	addParameter(p, 'atlas_id', 'ABCD3_cor10');
	addParameter(p, 'interp', 1); % nearest=0; linear=1; cubic=2; 

	parse(p, varargin{:})
	orient = p.Results.orient;
	atlas_id = p.Results.atlas_id;
	interp = p.Results.interp;  
	atlas_label = lower(strtok(atlas_id, '_')); % atlas entity of TractQuant_reg's per-variable file names

	% load the deformation and the transforms: TractQuant_reg's warp files (warp/), the forward warp and the
	%   affine its dwi maps were warped with; the atlas grid
	[parent_tq, ses_tq] = fileparts(regexprep(dirname_tractquant, '[\\/]+$', ''));
	[~, sub_tq] = fileparts(parent_tq);
	fname_var = @(name) fullfile(dirname_tractquant, 'warp', sprintf('%s_%s_atlas-%s_%s.mat', sub_tq, ses_tq, atlas_label, name));
	names = {'di1vol1', 'di2vol1', 'di3vol1', 'Mregaf', 'Mregrb', 'Matl', 'dimsatl'};
	w = struct();
	for k = 1:numel(names)
		if ~exist(fname_var(names{k}), 'file')
			error('%s not found: the warp needs TractQuant_reg''s warp files', fname_var(names{k}));
		end
		tmp = load(fname_var(names{k}));
		w.(names{k}) = tmp.measmat;
	end
	tq = struct('di1vol1', w.di1vol1, 'di2vol1', w.di2vol1, 'di3vol1', w.di3vol1);
	tq_corr = struct('M_reg_af', w.Mregaf, 'M_reg_rb', w.Mregrb, 'M_atl', w.Matl, 'dims_atl', w.dimsatl);
	D_fwd   = double(cat(4, tq.di2vol1, tq.di1vol1, tq.di3vol1)); % double, as in TractQuant_reg
	vol_ctx = ctx_mgh2ctx(vol, M_vol);
	atl_ctx = ctx_mgh2ctx(zeros(tq_corr.dims_atl, 'single'), tq_corr.M_atl); % atlas grid only

	% same resampling as volresfun_reg/_af/_rb in TractQuant_reg
	vol_reg = ctx_ctx2mgh(volwarp_fwd(vol_ctx, atl_ctx, tq_corr.M_reg_af, D_fwd, interp));
	if nargout > 1 % affine and rigid-body spaces only when asked for
		vol_af  = ctx_ctx2mgh(vol_resample_amd(vol_ctx, atl_ctx, tq_corr.M_reg_af, 1));
		vol_rb  = ctx_ctx2mgh(vol_resample_amd(vol_ctx, atl_ctx, tq_corr.M_reg_rb, 1));
	end
    PrintMemoryUsage
end

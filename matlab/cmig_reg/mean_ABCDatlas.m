function mean_ABCDatlas(dirname_out, atlas_id, dirname_atlas, modnamelist, varargin)

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Parse input parameters	
	p = inputParser;
	addParameter(p,'thresh',{'mean' '0.8'});
	addParameter(p,'s_thresh',0.5);
	addParameter(p,'subjfilt',[]);
	addParameter(p,'dirname_reg',[]);
	addParameter(p,'concat_flag', false); % if true, concatenate data on the fly 
	addParameter(p, 'fname_incl', []); 
    addParameter(p, 'var_incl', []); 
    addParameter(p, 'fname_volinfo', []);
    addParameter(p, 'corrvec_length', 11);
    addParameter(p, 'force', false);
    addParameter(p, 'study', 'ABCD');
    addParameter(p, 'release', []);
	
	parse(p,varargin{:})
	thresh = p.Results.thresh;
	s_thresh = p.Results.s_thresh;
	subjfilt = p.Results.subjfilt; 
	dirname_reg = p.Results.dirname_reg;
	concat_flag = p.Results.concat_flag;
	fname_incl = p.Results.fname_incl;
    var_incl = p.Results.var_incl;
    fname_volinfo = p.Results.fname_volinfo;
    corrvec_length = p.Results.corrvec_length;
    force = p.Results.force;
    study = p.Results.study;
    release = p.Results.release;

    if ~exist(dirname_out, 'dir')
		mkdir(dirname_out);
	end 

	% Log from here on. Milestones also go to a separate progress log, appended
	% and closed per line, because the diary buffers and can lag for hours.
	fname_log = sprintf('%s/mean_%s_%s_%s.log', dirname_out, study, atlas_id, datestr(now, 'yyyymmddTHHMMSS'));
	diary(fname_log);
	log_cleanup = onCleanup(@() diary('off')); %#ok<NASGU>
	fname_progress = strrep(fname_log, '.log', '_progress.log');
	% Record where this ran and what it had: a failure cannot be attributed to
	% memory pressure without knowing the host and how much was free.
	log_progress(fname_progress, '[env] host %s | matlab %s | pid %d | %s\n', ...
		char(java.net.InetAddress.getLocalHost().getHostName()), version('-release'), ...
		feature('getpid'), datestr(now));
	log_progress(fname_progress, '[env] %s\n', mem_summary());
	% Worker warnings reach the client with their stack trace rendered as
	% command-window HTML, three lines of noise per warning.
	warning('off', 'backtrace');

	if concat_flag & isempty(dirname_reg)
		error('dirname_reg must be specified if concat_flag is true')
	end
    if ~isempty(fname_incl) & isempty(var_incl)
        error('var_incl must be specified if fname_incl is provided')
    end

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % check if ouput files  already exist and force is false
    if ~force
        flist_out = fullfile(dirname_out, strcat(modnamelist, '.mat')); 
        % check if any of the output files exist
        for f = 1:length(flist_out)
            if exist(flist_out{f}, 'file')
                log_progress(fname_progress, 'Output file %s already exists. Moving on...\n', flist_out{f});
                % remove modname from modnamelist
                modnamelist = setdiff(modnamelist, modnamelist{f});
            end
        end
        if isempty(modnamelist)
            log_progress(fname_progress, 'All output files already exist. Exiting function.\n');
            return;
        end
    end

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
	% Subject info 
    [dirlist, corrmat, participant_id, session_id, datevec, ...
    timevec, vol_mask_sub, vol_mask_aseg, M_atl, M_reg_af_all] = ...
    create_volinfo(dirname_out, 'dirname_dtireg', dirname_reg, ...
                   'atlas_id', atlas_id, 'dirname_atlas', dirname_atlas, ...
                   'subjfilt', subjfilt, 'fname_volinfo', fname_volinfo, ...
                   'corrvec_length', corrvec_length, ...
                   'study', study, 'release', release);

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
	% masks from atlas and volinfo are the same 
    fname_atlas = sprintf('%s/atlas_dspace_%s.mat',dirname_atlas,atlas_id);
	log_progress(fname_progress, 'Loading atlas %s %s\n', fname_atlas, datestr(now));
	t_section = tic;
	load(fname_atlas);
	log_progress(fname_progress, '[timing] %-28s %8.1f s  (%s)\n', 'Load atlas', toc(t_section), datestr(now));
	ivec_mask = find(vol_mask_sub>=0.5);
    ivec_mask_aseg = find(vol_mask_aseg>=0.5);
    

    if ~isequal(ivec_mask_aseg, find(atlas_dspace.vol_mask_aseg>=0.5)) || ...
       ~isequal(ivec_mask, find(subsample_volume(atlas_dspace.vol_mask_aseg)>=0.5)) || ...
       ~isequal(M_atl, atlas_dspace.M_atl)
            error('Atlas mask and volinfo mask don''t match')
    end

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
	% select subjects which passs imaging QC if imginc_flag is true
	if ~isempty(fname_incl)
        % get file extension 
        [~, ~, ext] = fileparts(fname_incl);
        switch ext
            case '.csv'
                inctable = readtable(fname_incl);
            case '.tsv'
                inctable = readtable(fname_incl, 'Delimiter', '\t', 'FileType', 'text');
            case '.parquet'
                inctable = parquetread(fname_incl);
            otherwise
                error('Unsupported file extension: %s', ext);
        end
		idx_inctable_imginc = find(inctable.(var_incl)==1);
        % only keep subjects in dirlist that are also in inctable
		inctable = inctable(idx_inctable_imginc, :);
        particpant_id_inctable = inctable.participant_id;
        session_id_inctable =inctable.session_id;
        visitid_inctable = strcat(particpant_id_inctable, '_', session_id_inctable);
        visitid_dirlist = strcat(participant_id, '_', session_id);
        [dummy idx_keep IB] = intersect(visitid_dirlist, visitid_inctable, 'stable');
    else 
        idx_keep = 1:length(dirlist);
	end 

	dirlist_inc = dirlist(idx_keep);
    corrmat_inc = corrmat(idx_keep, :);
    participant_id_inc = participant_id(idx_keep);
    session_id_inc = session_id(idx_keep);
    datevec_inc = datevec(idx_keep);
    timevec_inc = timevec(idx_keep);

	%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%	
	% load concatenated data 
	% run roi and whole-brain modalities seperately 

	roi_mod = {'aseg' 'fiber' 'aparcaseg'};
	roi_mod = intersect(modnamelist, roi_mod);
	wholebrain_mod = setdiff(modnamelist, roi_mod);

	% get the mean corrmat
	corrmat_mean = mean(corrmat, 2);
	corrmat_mean_inc = corrmat_mean(idx_keep);

    dirname_mean = dirname_out;
	if ~exist(dirname_mean, 'dir')
		mkdir(dirname_mean);
	end 
	
	for modi=1:length(wholebrain_mod)
		fname_volmat = sprintf('%s/volmat_%s.mat',dirname_out, wholebrain_mod{modi});
		load(fname_volmat)
		for ti=1:size(thresh,1)
			t = str2num(thresh{ti, 2});
			if isempty(t)		
				t = thresh{ti, 2};
			end 
			switch thresh{ti, 1}
				case 'mean' 
					idx_thresh = find(corrmat_mean_inc>t);
					idx_keep = IA(idx_thresh); 
					%dirname_mean = sprintf('%s/thresh_%s%0.2f', dirname_out, thresh{ti,1}, t);
				case 'percentile'
					pct = prctile(corrmat_inc, t);
					idx_thresh = find(corrmat_inc(:,1)>pct(1) & corrmat_inc(:,2)>pct(2) & corrmat_inc(:,3)>pct(3) & corrmat_inc(:,4)>pct(4) & corrmat_inc(:,5)>pct(5) & corrmat_inc(:,6)>pct(6) ...
							& corrmat_inc(:,7)>pct(7) & corrmat_inc(:,8)>pct(8) & corrmat_inc(:,9)>pct(9) & corrmat_inc(:,10)>pct(10)  & corrmat_inc(:,11)>pct(11));
					idx_keep = IA(idx_thresh); 
					%dirname_mean = sprintf('%s/thresh_%s%0.2f', dirname_out, thresh{ti,1}, t);
				case 'none'
					idx_keep = 1:length(dirlist); 
					%dirname_mean = sprintf('%s/thresh_none', dirname_out);
					%dirname_mean = dirname_out;
			end 	
			subjlist = dirlist(idx_keep);
			volmat_keep = volmat(idx_keep, :);
		
			% filtering by subject
			if ~isempty(subjfilt); 
				[dummy IA IB] = intersect(subjfilt, subjlist, 'stable'); 
				subjlist = subjlist(IB);
				volmat_keep = volmat_keep(IB,:);
				%dirname_mean = sprintf('%s_subjfilt', dirname_mean);
				idx_keep = idx_keep(IB); 
			end 

			% calculate mean 
			vol_mean = nanmean(volmat_keep);
			vol_mean = single(vol_mean);
			% calculate standard deviation 
			vol_std = nanstd(volmat_keep);
			vol_std = single(vol_std); 	
            
            dirname_std = dirname_mean;
	
			% save mean 
			fname_out = sprintf('%s/volmat_%s_mean.mat', dirname_mean, wholebrain_mod{modi});
			save(fname_out,'vol_mean', 'subjlist', '-v7.3');

			% save std  
			fname_out = sprintf('%s/volmat_%s_std.mat', dirname_std, wholebrain_mod{modi});
			save(fname_out,'vol_std', 'subjlist', '-v7.3');

			try 
				vol_mean = fullvol(vol_mean, vol_mask_sub);
				fname_out = sprintf('%s/volmat_%s_mean100x100x130.mat', dirname_mean, wholebrain_mod{modi});
				save(fname_out,'vol_mean', 'subjlist', '-v7.3');
				
				vol_mean = upsample_volume(vol_mean);
				fname_out = sprintf('%s/volmat_%s_mean200x200x260.mat', dirname_mean, wholebrain_mod{modi});
				save(fname_out,'vol_mean', 'subjlist', '-v7.3');
				PrintMemoryUsage
				
				vol_std = fullvol(vol_std, vol_mask_sub);
				fname_out = sprintf('%s/volmat_%s_std100x100x130.mat', dirname_std, wholebrain_mod{modi});
				save(fname_out,'vol_std', 'subjlist', '-v7.3');

				vol_std = upsample_volume(vol_std);
				fname_out = sprintf('%s/volmat_%s_std200x200x260.mat', dirname_std, wholebrain_mod{modi});
				save(fname_out,'vol_std', 'subjlist', '-v7.3');
				PrintMemoryUsage
			catch 
				warning('dimensions of vol_mean do not match subsampled mask, using high-res mask instead'); 
				
				vol_mean = fullvol(vol_mean, vol_mask_aseg);
				fname_out = sprintf('%s/volmat_%s_mean200x200x260.mat', dirname_mean, wholebrain_mod{modi});
				save(fname_out,'vol_mean', 'subjlist', '-v7.3');
				PrintMemoryUsage

				vol_std = fullvol(vol_std, vol_mask_aseg);
				fname_out = sprintf('%s/volmat_%s_std200x200x260.mat', dirname_std, wholebrain_mod{modi});
				save(fname_out,'vol_std', 'subjlist', '-v7.3');
				PrintMemoryUsage
			end 
		end 
	end 

	% Subjects are loaded in parallel below; workers need this file on their path.
	pool_created = false;
	if ~isempty(roi_mod) && concat_flag && isempty(gcp('nocreate'))
		parpool;
		pool_created = true;
	end
	pool = gcp('nocreate');
	if ~isempty(pool)
		addAttachedFiles(pool, {mfilename('fullpath')});
		pctRunOnAll(sprintf('addpath(''%s'');', fileparts(mfilename('fullpath'))));
		log_progress(fname_progress, '[env] pool %d workers | %s\n', ...
			pool.NumWorkers, mem_summary());
	end

	for modi=1:length(roi_mod)
		for ti=1:size(thresh,1)
			t = thresh{ti, 2};
			switch thresh{ti, 1}
				case 'mean' 
					idx_thresh = find(corrmat_mean_inc>t);
					%dirname_mean = sprintf('%s/thresh_%s%0.2f_s%0.2f', dirname_out, thresh{ti,1}, t, s_thresh);
				case 'percentile'
					pct = prctile(corrmat_inc, t);
					idx_thresh = find(corrmat_inc(:,1)>pct(1) & corrmat_inc(:,2)>pct(2) & corrmat_inc(:,3)>pct(3) & corrmat_inc(:,4)>pct(4) & corrmat_inc(:,5)>pct(5) & corrmat_inc(:,6)>pct(6) ...
							& corrmat_inc(:,7)>pct(7) & corrmat_inc(:,8)>pct(8) & corrmat_inc(:,9)>pct(9) & corrmat_inc(:,10)>pct(10)  & corrmat_inc(:,11)>pct(11));
					%dirname_mean = sprintf('%s/thresh_%s%0.2f_s%0.2f', dirname_out, thresh{ti,1}, t, s_thresh);
				case 'none'
					idx_thresh = 1:length(dirlist_inc); 
					%dirname_mean = sprintf('%s/thresh_none', dirname_out);
			end 	
			dirlist_inc_thresh = dirlist_inc(idx_thresh);
			corrmat_inc_thresh = corrmat_inc(idx_thresh,:);
			participant_id_inc_thresh = participant_id_inc(idx_thresh,:);
			session_id_inc_thresh = session_id_inc(idx_thresh);			
			datevec_inc_thresh = datevec_inc(idx_thresh);
			timevec_inc_thresh = timevec_inc(idx_thresh);
			subjlist = dirlist_inc_thresh;			
		
			% filtering by subject
			if ~isempty(subjfilt); 
				[dummy IA IB] = intersect(subjfilt, subjlist, 'stable'); 
				subjlist = subjlist(IB);
			end 

			if ~concat_flag
				fname = sprintf('%s/volmat_%s.mat', dirname_out, roi_mod{modi});
				load(fname);
				[dummy IA IB] = intersect(subjlist, dirlist, 'stable');
				volmat_keep = volmat(:, IB);	
			
				volmat_prob = zeros([size(vol_mask_aseg) length(roinames)]);
				volmat_prob_rgb = zeros([size(vol_mask_aseg) length(roinames) 3]);
				volmat_prob_rgbsum = zeros([size(vol_mask_aseg) 3]);
				for r=1:length(roinames)
					roi = zeros(size(vol_mask_aseg));
					for d=1:length(idx_keep)
						roi_subj = zeros(size(vol_mask_aseg));
						if ~isempty(volmat_keep{r,d})
							in = find(volmat_keep{r,d}.s>=s_thresh);
							roi_subj(volmat_keep{r,d}.ivec(in)) = 1;
							roi = roi + roi_subj;
						else
							continue
						end
					end
					%G = length(idx_keep);
					G = sum(isfinite(sum(volmat_keep,2))); % number of subjects of this??? 
					volmat_prob(:,:,:,r) = roi./G;
					volmat_prob_rgbtmp = volmat_prob(:,:,:,r);
					volmat_prob_rgbtmp = cat(4, volmat_prob_rgbtmp*roirgb(r,1), volmat_prob_rgbtmp*roirgb(r,2), volmat_prob_rgbtmp*roirgb(r,3));
					volmat_prob_rgb(:,:,:,r,:) = volmat_prob_rgbtmp;
					volmat_prob_rgbsum = volmat_prob_rgbsum + volmat_prob_rgbtmp;
				end
			else 
				roi_name = roi_mod{modi};
				roi_name_reg = strcat('vols_', roi_name, '_reg_sparse');
				if contains(roi_name, 'aseg')
					[roicodes_lut, roinames_lut, rgbv_lut] = fs_colorlut();
				else
					fibers_csv = reg_support_file('DTI_Fiber', 'DTI_Fiber_Legend.csv');
					fiber_legend = readtable(fibers_csv);
				end 
				indlist = eval(sprintf('atlas_dspace.indlist_%s', roi_name));
				volmat_prob = zeros([size(vol_mask_aseg) length(indlist)]);
				volmat_prob_rgb = zeros([size(vol_mask_aseg) length(indlist) 3]);
				volmat_prob_rgbsum = zeros([size(vol_mask_aseg) 3]);
				roicodes = indlist;
				if contains(roi_name, 'aseg')
					lut_rows = find(ismember(roicodes_lut, indlist));
					roinames = roinames_lut(lut_rows);
					roirgb = rgbv_lut(lut_rows,1:3)./255;
					% add cc 
				else 
					idx_in = find(ismember(fiber_legend.FiberNumber, indlist));
					roinames = fiber_legend.FiberName(idx_in);
					clear roirgb
					for i=1:length(idx_in)
						roirgb(i,:) = str2num(fiber_legend.ColorRGB{idx_in(i)});
					end
					roirgb = roirgb/255;
				end
				% Load subjects in parallel. Each worker reduces its subject to the
				% voxel indices above s_thresh per ROI (a few MB) instead of returning
				% the raw sparse cell (~330 MB), then the client accumulates them.
				n_subj = length(dirlist_inc_thresh);
				nvox = numel(vol_mask_aseg);
				subj_idx = cell(n_subj,1);
				subj_err = cell(n_subj,1);
				subj_warn = cell(n_subj,1);
				dq = parallel.pool.DataQueue;
				% Workers send their loop index, not a token: if a worker dies MATLAB
				% re-runs its iterations elsewhere, and counting tokens would report
				% more than 100%. 'seen' is a handle, so the callback mutates it in place.
				hb = containers.Map('KeyType', 'char', 'ValueType', 'any');
				hb('seen') = containers.Map('KeyType', 'double', 'ValueType', 'logical');
				hb('distinct') = 0;
				hb('tokens') = 0;
				hb('total') = n_subj;
				hb('every') = max(1, round(n_subj/100));
				hb('t0') = tic;
				hb('log') = fname_progress;
				hb('label') = roi_name;
				hb_listener = afterEach(dq, @(d) progress_tick(hb, d)); %#ok<NASGU>
				t_section = tic;
				parfor diri = 1:n_subj
					[subj_idx{diri}, subj_err{diri}, subj_warn{diri}] = ...
						roi_subject_worker(dirlist_inc_thresh{diri}, ...
						dirname_reg, atlas_id, roi_name, indlist, s_thresh);
					send(dq, diri);
				end
				log_progress(fname_progress, '[env] after parfor: %s\n', mem_summary());
				n_rerun = hb('tokens') - hb('distinct');
				log_progress(fname_progress, '[timing] %-28s %8.1f s  (%s), %d of %d iteration(s) re-executed\n', ...
					sprintf('Load subjects %s', roi_name), toc(t_section), datestr(now), n_rerun, n_subj);

				t_section = tic;
				nfail = 0;
				for diri = 1:n_subj
					if ~isempty(subj_err{diri})
						nfail = nfail + 1;
						log_progress(fname_progress, '  failed %s: %s\n', ...
							dirlist_inc_thresh{diri}, subj_err{diri});
						continue;
					end
					idxc = subj_idx{diri};
					for r = 1:length(indlist)
						if isempty(idxc{r})
							continue;
						end
						% accumulate straight into slice r of the 4-D array
						lin = (r-1)*nvox + double(idxc{r});
						volmat_prob(lin) = volmat_prob(lin) + 1;
					end
					subj_idx{diri} = [];
				end
				% Warnings raised on workers would otherwise reach only the diary,
				% which buffers; report them here as counts per distinct message.
				wmask = ~cellfun(@isempty, subj_warn);
				if any(wmask)
					[wu, ~, wi] = unique(subj_warn(wmask));
					wc = accumarray(wi, 1);
					log_progress(fname_progress, 'Worker warnings (%d subject(s)):\n', sum(wmask));
					for wk = 1:length(wu)
						log_progress(fname_progress, '  %5d x %s\n', wc(wk), wu{wk});
					end
				end
				clear subj_idx subj_err subj_warn
				log_progress(fname_progress, '[timing] %-28s %8.1f s  (%s), %d subject(s) failed\n', ...
					sprintf('Accumulate %s', roi_name), toc(t_section), datestr(now), nfail);
				% Divide by the subjects actually accumulated: a failed subject
				% contributes nothing, so counting it here would bias every
				% probability low.
				G = n_subj - nfail;
				for r=1:length(indlist)
					volmat_prob(:,:,:,r) = volmat_prob(:,:,:,r)./G;
					volmat_prob_rgbtmp = volmat_prob(:,:,:,r);
					volmat_prob_rgbtmp = cat(4, volmat_prob_rgbtmp*roirgb(r,1), volmat_prob_rgbtmp*roirgb(r,2), volmat_prob_rgbtmp*roirgb(r,3));
					volmat_prob_rgb(:,:,:,r,:) = volmat_prob_rgbtmp;
					volmat_prob_rgbsum = volmat_prob_rgbsum + volmat_prob_rgbtmp;
				end 
			end 
			volmat_prob = single(volmat_prob);
			volmat_prob_rgb = single(volmat_prob_rgb);
			volmat_prob_rgbsum = single(volmat_prob_rgbsum);
			% save 
			if ~exist(dirname_mean, 'dir')
				mkdir(dirname_mean);
			end 
			% separate combined roi vol
			fname_out = sprintf('%s/%s.mat', dirname_mean, roi_mod{modi});
			save(fname_out, 'volmat_prob', 'volmat_prob_rgb', 'volmat_prob_rgbsum', ...
                            'roinames', 'roirgb', 'roicodes', 'subjlist', ...
                            'vol_mask_aseg', 'vol_mask_sub', ...
                            '-v7.3', '-nocompression');
			PrintMemoryUsage
		end 
	end

	if pool_created
		delete(gcp('nocreate'));
	end
end

function s = mem_summary()
% One-line memory summary: this process's resident size plus what the host has
% left. Reads /proc directly rather than shelling out, reports each field
% independently, and names the reason on failure instead of hiding it.
	parts = {};
	fails = {};
	rss = proc_field_kb(sprintf('/proc/%d/status', feature('getpid')), 'VmRSS');
	if isnan(rss)
		fails{end+1} = 'VmRSS';
	else
		parts{end+1} = sprintf('rss %.1f GB', rss/1048576);
	end
	tot = proc_field_kb('/proc/meminfo', 'MemTotal');
	avl = proc_field_kb('/proc/meminfo', 'MemAvailable');
	if isnan(tot) || isnan(avl)
		fails{end+1} = 'meminfo';
	else
		parts{end+1} = sprintf('host total %.0f GB, available %.0f GB', ...
			tot/1048576, avl/1048576);
	end
	if isempty(parts)
		s = sprintf('memory unavailable (could not read: %s)', strjoin(fails, ', '));
	else
		s = strjoin(parts, ' | ');
		if ~isempty(fails)
			s = sprintf('%s | unread: %s', s, strjoin(fails, ', '));
		end
	end
end

function v = proc_field_kb(fname, key)
% Value in kB of a '<key>: <number> kB' line in a /proc file, NaN if absent.
	v = NaN;
	fid = fopen(fname, 'r');
	if fid == -1
		return;
	end
	try
		while true
			ln = fgetl(fid);
			if ~ischar(ln)
				break;
			end
			if strncmp(ln, [key ':'], length(key)+1)
				n = sscanf(ln(length(key)+2:end), '%f', 1);
				if ~isempty(n)
					v = n;
				end
				break;
			end
		end
	catch
	end
	fclose(fid);
end

function progress_tick(hb, diri)
% Count distinct completed indices. A re-executed iteration (after a worker
% dies) arrives twice; it is counted in 'tokens' only, so progress cannot
% exceed 100% and the re-execution stays visible.
	hb('tokens') = hb('tokens') + 1;
	seen = hb('seen');
	if isKey(seen, diri)
		return;
	end
	seen(diri) = true;
	n = hb('distinct') + 1;
	hb('distinct') = n;
	if mod(n, hb('every')) == 0 || n == hb('total')
		el = toc(hb('t0'));
		eta = (hb('total') - n) * el / n;
		extra = hb('tokens') - n;
		suffix = '';
		if extra > 0
			suffix = sprintf('  (%d re-executed)', extra);
		end
		log_progress(hb('log'), '[progress] %s %d/%d (%.0f%%) %.2f subj/s elapsed %.1f h ETA %.1f h -> %s%s\n', ...
			hb('label'), n, hb('total'), 100*n/hb('total'), n/el, el/3600, eta/3600, datestr(now + eta/86400), suffix);
	end
end 

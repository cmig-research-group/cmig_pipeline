function [dirlist, corrmat, participant_id, session_id, datevec, ...
          timevec, vol_mask_sub, vol_mask_aseg, M_atl, M_reg_af_all, ...
          fname_volinfo_out] = create_volinfo(dirname_out, varargin)
    % create vol_info.mat file for concatenated data in dirname_out
    % if vol_info.mat already exists in dirname_out, check if it matches
    % the provided subject list (subjfilt). If not, filter or copy as needed.
    % If no vol_info.mat exists, create one using the provided parameters.  
    % 
    % Required input:
    %   dirname_out - output directory where vol_info.mat will be created
    % 
    % Optional inputs (name-value pairs):
    %   dirname_dtireg - directory or cell array of directories containing dtireg data
    %   atlas_id - atlas identifier string
    %   dirname_atlas - directory containing atlas files        
    %   fname_volinfo - path to an existing vol_info.mat file to use
    %   subjfilt - cell array of subject-session IDs to filter
    %   study - study name (default: 'ABCD')
    %   release - data release version
    %   corrvec_length - length of correlation vector (default: 11)
    %
    % Output:
    %   the vol_info variables, plus fname_volinfo_out - path to the
    %   vol_info.mat in dirname_out, for callers that need to append to it
    %

    p = inputParser;
    addRequired(p, 'dirname_out', @ischar);
    addParameter(p, 'dirname_dtireg', [], @(x) ischar(x) || iscell(x));
    addParameter(p, 'atlas_id', '', @ischar);
    addParameter(p, 'dirname_atlas', '', @ischar);
    addParameter(p, 'subjfilt', [], @(x) iscell(x) || isempty(x));
    addParameter(p, 'fname_volinfo', [], @(x) ischar(x) || isempty(x));
    addParameter(p, 'corrvec_length', 11, @isnumeric);
    addParameter(p, 'study', 'ABCD', @ischar);
    addParameter(p, 'release', [], @(x) ischar(x) || isempty(x));    
    addParameter(p, 'force', false, @islogical);

    parse(p, dirname_out, varargin{:});
    dirname_out = p.Results.dirname_out;
    dirname_dtireg = p.Results.dirname_dtireg;
    atlas_id = p.Results.atlas_id;
    dirname_atlas = p.Results.dirname_atlas;
    subjfilt = p.Results.subjfilt;
    fname_volinfo = p.Results.fname_volinfo;
    corrvec_length = p.Results.corrvec_length;
    study = p.Results.study;
    release = p.Results.release;    
    force = p.Results.force;

    % Subject info 
    fname_volinfo_out = sprintf('%s/vol_info.mat', dirname_out);
    
    if exist(fname_volinfo, 'file')
	    fprintf('Loading vol_info file %s %s\n', fname_volinfo, datestr(now));
	    load(fname_volinfo);
	    if ~isempty(subjfilt)
	    	% if you are filtering by subjects and volinfo already exists make sure they agree
	    	% or save in new directory
	    	if ~isequal(subjfilt, dirlist);
	    		%error('A volinfo.mat already exists in this output directory and does not match the subject list you have provided');
	    		%return 
	    		warning('A vol_info.mat already exists and does not match the subject list you have provided.' );
                warning('Filtering vol_info to match subject list.');
                [dummy IA IB] = intersect(subjfilt, dirlist, 'stable');
                dirlist = dirlist(IB);
                M_reg_af_all = M_reg_af_all(IB);
                corrmat = corrmat(IB,:);
                datevec = datevec(IB);
                participant_id = participant_id(IB);
                release = release;
                session_id = session_id(IB);
                timevec = timevec(IB);
                % need to save new vol_info.mat
                save(fname_volinfo_out, 'dirlist', 'corrmat', 'participant_id', 'session_id', 'datevec', ...
                            'timevec', 'vol_mask_sub', 'vol_mask_aseg', 'M_atl', 'M_reg_af_all', ...
                            'study', 'release', '-v7.3', '-nocompression');
	    	end 
	    elseif ~strcmp(fname_volinfo, fname_volinfo_out)
            % check if any vol_info.mat exists in dirname_out
            if exist(fname_volinfo_out, 'file')
                warning('A vol_info.mat file already exists in the output directory. Overwriting the existing vol_info.mat file with the one you have provided.');
            end
            % copy fname_volinfo to dirname_out
            [success, message, messageID] = copyfile(fname_volinfo, fname_volinfo_out);
            if ~success
                error('Failed to copy vol_info.mat file to output directory: %s', message);
            else
                fprintf('Copied vol_info.mat file to output directory: %s\n', dirname_out);
            end        
	    end
	elseif exist(fname_volinfo_out, 'file') && ~force
        fprintf('Loading vol_info file %s %s\n', fname_volinfo_out, datestr(now));
	    load(fname_volinfo_out);
    else 
		clear corrmat
        fprintf('Creating file vol_info ''%s''\n', fname_volinfo_out);
		% atlas files 
		fname_atlas = sprintf('%s/atlas_dspace_%s.mat', dirname_atlas, atlas_id);
		load(fname_atlas);
		vol_mask_aseg = atlas_dspace.vol_mask_aseg;
		vol_mask_sub = subsample_volume(vol_mask_aseg);
		ivec_mask = find(vol_mask_sub>=0.5);
		M_atl = atlas_dspace.M_atl;

        save_vars = {'dirlist', 'corrmat', 'participant_id', 'session_id', 'datevec', ...
                     'timevec', 'vol_mask_sub', 'vol_mask_aseg', 'M_atl', 'M_reg_af_all', ...
                     'study', 'release'};

        if ~exist('dirlist', 'var') || isempty(dirlist)
            % Try BIDS format first (sub-*/ses-*), fall back to DTIREG_* for old data
            dirlist_tmp = dir(sprintf('%s/sub-*/ses-*', dirname_dtireg));
            if ~isempty(dirlist_tmp)
                dirlist = fullfile({dirlist_tmp.folder}', {dirlist_tmp.name}');
                dirlist = extractAfter(dirlist, [dirname_dtireg '/']);
            else
                dirlist_tmp = dir(sprintf('%s/DTIREG_*', dirname_dtireg));
                dirlist = {dirlist_tmp.name}';
            end
        end
		
		if ~isempty(subjfilt);
			[dummy IA IB] = intersect(subjfilt, dirlist, 'stable');
			dirlist = dirlist(IB);
		end
	
		participant_id= cell(size(dirlist)); 
		sitevec = cell(size(dirlist)); 
		datevec = cell(size(dirlist)); 
		timevec = cell(size(dirlist));
		session_id = cell(size(dirlist));
        agevec = NaN(size(dirlist));
        sexvec = NaN(size(dirlist));
        birthweightvec = NaN(size(dirlist));
        ga_birthvec = NaN(size(dirlist));

		if ~exist('corrmat','var')
			corrmat = NaN(length(dirlist), corrvec_length);
		end
        if ~exist('M_reg_af_all','var')
            M_reg_af_all = cell(size(dirlist));
        end
        corrmat_sized = false;
		for diri=1:length(dirlist)
			dirname = dirlist{diri};
            if iscell(dirname_dtireg)
                dirname_dtireg_tmp = dirname_dtireg{diri};
            else
                dirname_dtireg_tmp = dirname_dtireg;
            end
            dirname_dtireg_subj = sprintf('%s/%s', dirname_dtireg_tmp, dirname);
			fname_reg = sprintf('%s/DT_reg_%s.mat', dirname_dtireg_subj, atlas_id);
			fname_reg_corr = strrep(fname_reg,'.mat','_corr.mat');
			if mod(diri,100)==0
				fprintf(1,'%d/%d: %s (%s)\n', diri, length(dirlist), dirname, datestr(now)); % Project completion time
			end
			% TractQuant_reg's per-variable files where there are (written by every run), else _corr.mat
			fstem_var = sprintf('%s/warp/%s_atlas-%s_', dirname_dtireg_subj, strrep(dirname, '/', '_'), lower(strtok(atlas_id, '_')));
			if ~exist(fname_reg_corr,'file') && ~exist([fstem_var 'corrvec.mat'],'file')
				continue; 
			end
			try
				if exist([fstem_var 'corrvec.mat'],'file')
					corrvec = h5read([fstem_var 'corrvec.mat'], '/measmat');
					M_reg_af = h5read([fstem_var 'Mregaf.mat'], '/measmat');
				else
					load(fname_reg_corr, 'corrvec', 'M_reg_af');
				end
                if ~corrmat_sized
                    if size(corrmat,2) ~= length(corrvec)
                        corrmat = NaN(length(dirlist), length(corrvec));
                    end
                    corrmat_sized = true;
                end
				corrmat(diri,:) = corrvec;
                M_reg_af_all{diri} = M_reg_af;
			catch
				fprintf(1,'%5d: loading corrvec from %s failed\n',diri,fname_reg_corr)
				continue
			end

			switch study
                case 'ABCD'
                    % BIDS format: sub-xxx/ses-xxx
                    tmp = regexp(dirlist{diri}, '^sub-(?<SubjID>\w+)/ses-(?<eventname>\w+)', 'names');
                    if ~isempty(tmp)
                        participant_id{diri} = ['sub-' tmp.SubjID];
                        session_id{diri}     = ['ses-' tmp.eventname];
                    else
                        % Old DTIREG_ format for backward compatibility
                        tmp = regexp(dirlist{diri}, '^DTIREG_(?<site>\w+)_(?<SubjID>\w+)_(?<eventname>\w+)_(?<date>\d+).(?<time>\d+)', 'names');
                        if ~isempty(tmp)
                            participant_id{diri} = map_participant_id(tmp.SubjID);
                            session_id{diri}     = map_session_id(tmp.eventname);
                            sitevec{diri}        = tmp.site;
                            datevec{diri}        = tmp.date;
                            timevec{diri}        = tmp.time;
                        else
                            warning('create_volinfo: unrecognised dirname format, skipping: %s', dirlist{diri});
                            continue;
                        end
                    end
			    case 'UKB'
				    tmp = regexp(dirlist{diri}, '^DTIREG_(?<SubjID>\w+)_(?<eventname>\w+)_(?<date>\d+).(?<time>\d+)',   'names');
				    participant_id{diri} = tmp.SubjID;
				    session_id{diri} = tmp.eventname;
				    datevec{diri} = tmp.date;
				    timevec{diri} = tmp.time;
                case 'HBCD'
                    try 
                        load(fname_reg_corr, 'pma_scan', 'ga_birth', 'birthweight', 'sex');
                        agevec(diri) = pma_scan;
                        ga_birthvec(diri) = ga_birth;
                        birthweightvec(diri) = birthweight;
                        sexvec(diri) = sex;
                    catch
                        fprintf(1,'Warning: loading demographics from %s failed\n', fname_reg)
                        continue
                    end
                    tmp = regexp(dirlist{diri}, 'sub-(?<SubjID>\w+)/ses-(?<eventname>\w+)','names');
                    participant_id{diri} = ['sub-' tmp.SubjID];
                    session_id{diri} = ['ses-' tmp.eventname];
                case 'ADNI'
                    tmp = regexp(dirlist{diri}, '^DTIREG_(?<SubjID>\w+_S_\w+)_(?<eventname>[\d\-]+)_(?<date>\d+).(?<time>\d+)', 'names');
                    participant_id{diri} = ['sub-' tmp.SubjID];
                    session_id{diri} = ['ses-' tmp.eventname];
                    datevec{diri} = tmp.date;
                    timevec{diri} = tmp.time;
			end 
		end
        if strcmp(study, 'HBCD')
            save_vars = [save_vars, 'agevec', 'sexvec', 'birthweightvec', 'ga_birthvec'];
        end
        if isempty(dirlist)
            error('No subjects in dirlist');
        end
        save(fname_volinfo_out, save_vars{:}, '-v7.3', '-nocompression');
	end 
end 

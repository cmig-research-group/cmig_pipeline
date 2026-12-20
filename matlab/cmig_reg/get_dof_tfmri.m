function dof = get_dof_tfmri(dirname_fmri, varargin)
% get_dof_tfmri: Get degrees of freedom for tfMRI analyses
%
% Input:
%   dirname_fmri: directory containing tfMRI proc_bold subdirectories
%   tasknames: cell array of task names, e.g. {'MID', 'SST', 'nBack'}
% Optional input:
%   'infix_fmri': infix string for fmri analysis directories (default: 'MINT')
%   'analysis_outfix': outfix string for analysis directories
%   'concat_flag': 'ind' (default), 'concat', or 'both' for individual runs, concatenated runs, or both
% 
% Output:
% dof : degrees of freedom 
%
% 
p = inputParser;
addRequired(p, 'dirname_fmri', @ischar);
addParameter(p, 'tasknames', {'MID', 'SST', 'nBack'}, @(x) (iscellstr(x) || ischar(x) || isstring(x)) && ...
                                 all(ismember(x, {'MID', 'SST', 'nBack'})));
addParamValue(p, 'infix_fmri', 'corr_resBOLD', @ischar);
addParamValue(p, 'analysis_outfix', 'analysis', @ischar);
addParamValue(p, 'concat_flag', 'ind', @(x) ismember(x, {'ind', 'concat', 'both'}));

parse(p, dirname_fmri, varargin{:});
dirname_fmri = p.Results.dirname_fmri;
tasknames = p.Results.tasknames;
infix_fmri = p.Results.infix_fmri; 
analysis_outfix = p.Results.analysis_outfix;
concat_flag = p.Results.concat_flag;

if ischar(tasknames) || isstring(tasknames)
    tasknames = {tasknames};
end
dof = struct();
for t = 1:length(tasknames)
    taskname = tasknames{t};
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
		%warning('%s: No %s analysis directories found in %s\n', mfilename, taskname, dirname_fmri);
		continue;
	else
		%fprintf('Found %d %s analysis directories in %s\n', ndirs, taskname, dirname_fmri);
		for k=1:ndirs
			taskdir = dlist_analysis(k).name;
			%fprintf('Processing %s/%s %s\n', dlist_analysis(k).folder, taskdir, datestr(now));
			% get scans of each run 
			nrun = extractBetween(taskdir, 'run_', sprintf('_%s', infix_fmri));
			fname_dof = dir(fullfile(dlist_analysis(k).folder, taskdir, ['*_run_' nrun{:} '_' infix_fmri '_dof.mat']));
            if ~isempty(fname_dof)
                fname_dof = fullfile(fname_dof.folder, fname_dof.name);
			    tmp = load(fname_dof);
				dof_tmp = max(tmp.dof);
            else 
				fprintf('WARNING: missing dof file for %s\n', fullfile(dlist_analysis(k).folder, taskdir, ['*_run_' nrun{:} '_' infix_fmri '_dof.mat']));
				dof_tmp = NaN;
            end
            dof.(taskname).(['r0' nrun{:}]) = dof_tmp;
        end 
    end 
end 

end 

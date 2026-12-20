function cmig_run_bids_module(module_name,varargin)
%function cmig_run_bids_module(module_name,[args])
%
% Purpose: run one cmig bids module, selected by name, so that a single
%   compiled executable can serve every module
%
% Required Input:
%   module_name: name of the module function (e.g. 'cmig_proc_bids_func')
%
% Optional Input:
%   args: passed unchanged to the module, in the module's own order
%     (positional arguments, then 'key',value pairs)
%
% A resource error (cmig_is_resource_error) from the module is written to the
%   module's status file with errcode 1, and the app exits nonzero
%
% Environment:
%   CMIG_MATLAB_NTHREADS: number of computational threads (maxNumCompThreads);
%     if not set, MATLAB's default (the cores available)
%
% Created:  10/06/2026 by Don Hagler
% Prev Mod: 12/14/2026 by Don Hagler
% Last Mod: 12/19/2026 by Don Hagler
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% the compiler does not follow feval of a name held in a string, so the
%   modules are listed here to be included in the build
%#function cmig_proc_bids_anat cmig_proc_bids_func
%#function cmig_analyze_bids_anat cmig_analyze_bids_func cmig_analyze_bids_dwi
%#function cmig_rawqc_bids
%#function cmig_postqc_bids_anat cmig_postqc_bids_func cmig_postqc_bids_dwi
%#function cmig_postqc_bids_fsurf cmig_postqc_bids_fmap
%#function cmig_concat_bids_sessions
%#function cmig_reg_bids

module_names = {...
  'cmig_proc_bids_anat','cmig_proc_bids_func',...
  'cmig_analyze_bids_anat','cmig_analyze_bids_func','cmig_analyze_bids_dwi',...
  'cmig_rawqc_bids',...
  'cmig_postqc_bids_anat','cmig_postqc_bids_func','cmig_postqc_bids_dwi',...
  'cmig_postqc_bids_fsurf','cmig_postqc_bids_fmap',...
  'cmig_concat_bids_sessions','cmig_reg_bids'};

if ~mmil_check_nargs(nargin,1), return; end

if ~ismember(module_name,module_names)
  error('%s: unknown module %s; expected one of: %s',...
    mfilename,module_name,strjoin(module_names,', '));
end

% a fixed thread count, since MATLAB's results depend on its thread count,
%   which otherwise follows the host
nthreads = str2double(getenv('CMIG_MATLAB_NTHREADS'));
if ~isnan(nthreads) && nthreads > 0
  maxNumCompThreads(nthreads);
end
fprintf('%s: %d computational threads\n',mfilename,maxNumCompThreads);

startdate = datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF');
try
  feval(module_name,varargin{:});
catch me
  if ~cmig_is_resource_error(me), rethrow(me); end
  % a resource error (e.g. out of memory): the module's status with errcode 1
  %   and the message, then a nonzero exit, so the job is retried
  errmsg = me.message;
  if ~isempty(me.stack)
    errmsg = sprintf('%s (in %s at line %d)',errmsg,me.stack(1).name,me.stack(1).line);
  end
  write_resource_status(module_name,varargin,errmsg,startdate);
  if isdeployed
    fprintf(2,'%s: ERROR: %s\n',mfilename,getReport(me,'extended','hyperlinks','off'));
    exit(1);
  end
  rethrow(me);
end

return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function write_resource_status(module_name,args,errmsg,startdate)
  % the status file the module writes (as cmig_run_bids_module.py
  %   status_file names it); cmig_concat_bids_sessions writes its own
  switch module_name
    case {'cmig_proc_bids_anat','cmig_proc_bids_func','cmig_rawqc_bids'}
      npos = 4;
    case 'cmig_reg_bids'
      npos = 6;
    case 'cmig_concat_bids_sessions'
      return;
    otherwise
      npos = 5;
  end
  if length(args) < npos, return; end
  participant_id = args{1}; session_id = args{2}; output_rootdir = args{npos};
  opts = struct();
  for i=npos+1:2:length(args)-1
    if ischar(args{i}) && isvarname(args{i}), opts.(args{i}) = args{i+1}; end
  end
  switch module_name
    case 'cmig_proc_bids_anat'
      modality = 'anat'; status_module = 'desc-proc';
    case 'cmig_proc_bids_func'
      modality = 'func'; status_module = 'desc-proc';
    case 'cmig_rawqc_bids'
      modality = get_opt(opts,'modality'); status_module = 'desc-rawqc';
    case 'cmig_analyze_bids_anat'
      modality = 'anat'; status_module = 'desc-analyze';
    case 'cmig_analyze_bids_func'
      modality = 'func';
      status_module = sprintf('task-%s_desc-analyze',get_opt(opts,'task'));
    case 'cmig_analyze_bids_dwi'
      modality = 'dwi'; status_module = 'desc-analyze';
    case 'cmig_reg_bids'
      % the warp status, which cmig_run_bids_module.py reads for the module
      modality = 'warp'; status_module = 'desc-reg';
    case 'cmig_postqc_bids_fmap'
      modality = 'fmap'; status_module = 'desc-postqc';
      acq_types = get_opt(opts,'acq_types');
      if ischar(acq_types), acq_types = {acq_types}; end
      if iscell(acq_types) && numel(acq_types)==1
        status_module = sprintf('acq-%s_desc-postqc',acq_types{1});
      end
    otherwise
      modality = regexprep(module_name,'^cmig_postqc_bids_','');
      status_module = 'desc-postqc';
  end
  if isempty(modality), return; end
  outdir = sprintf('%s/%s/%s/%s',output_rootdir,participant_id,session_id,modality);
  try
    cmig_write_status(participant_id,session_id,outdir,status_module,1,errmsg,[],startdate);
  catch me
    fprintf(2,'%s: ERROR: failed to write status: %s\n',mfilename,me.message);
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function val = get_opt(opts,name)
  % an option's value; a deployed value is a string, parsed as the modules do
  val = [];
  if ~isfield(opts,name), return; end
  val = opts.(name);
  if ischar(val), val = cmig_parseval(val); end
return;

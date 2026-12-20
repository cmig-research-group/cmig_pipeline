function [outdir,errcode,errmsg] = cmig_reg_bids(participant_id,session_id,proc_rootdir,fsurf_rootdir,analysis_rootdir,output_rootdir,varargin)
%function [outdir,errcode,errmsg] = cmig_reg_bids(participant_id,session_id,proc_rootdir,fsurf_rootdir,analysis_rootdir,output_rootdir,[options])
%
% Purpose: register a session's dMRI and anatomy to the TractQuant atlas
%   (TractQuant_reg), then warp its tfMRI maps (applyTractQuant_tfmri, one
%   status per task) and optionally its DWI data (applyTractQuant_dwi)
%
% Required Input:
%   participant_id: participant identifier string
%     e.g. 'sub-XXXXXXXX'
%   session_id: session identifier string
%     e.g. 'ses-00A'
%   proc_rootdir: BIDS processed derivatives root directory
%   fsurf_rootdir: BIDS freesurfer derivatives root directory
%   analysis_rootdir: BIDS analysis derivatives root directory
%   output_rootdir: BIDS output root directory (cmig_reg)
%
% Optional Input ('key',value):
%   'atlasdir': directory with atlas_dspace_{atlas_id}.h5 or .mat
%     {default = $CMIG_PIPELINE_ATLASDIR/{atlas_id}}
%   'atlas_id': TractQuant atlas
%     {default = 'ABCD3_cor10'}
%   'tasks': tfMRI task labels to warp (mid, sst, nback; others are
%     ignored); empty for every such task with func analysis maps and an
%     analyze status with errcode 0
%     {default = []}
%   'tfmri_flag': [0|1] whether to warp the tfMRI maps
%     {default = 1}
%   'dwi_flag': [0|1] whether to warp the DWI series (in the dwi status)
%     {default = 0}
%   'save_mat': [0|1] whether to also write the DT_reg_{atlas_id}*.mat files
%     {default = 0}
%   'verbose': [0|1] display status messages
%     {default = 1}
%   'forceflag': [0|1] overwrite existing output files
%     {default = 0}
%
% Output:
%   outdir: session output directory, {output_rootdir}/{participant_id}/{session_id}
%   errcode: 0 if registration, every output block, every requested tfMRI
%     task and the DWI series succeeded, 1 if not
%   errmsg: error message string if errcode=1, otherwise []
%
% Status files ({participant_id}_{session_id}_..._status.tsv), one per folder:
%   warp/..._desc-reg  the registration: warps, transforms, QC, mask checksum
%   anat/..._desc-reg  anat volumes, surfaces, aseg and aparc+aseg ROIs
%   dwi/..._desc-reg   DTI, RSI, synthesized nu, fiber ROIs, and the DWI
%                      series when dwi_flag (dwi_flag column)
%   func/..._task-{task}_desc-reg per task
%   With no tasks given, a task not selected (no beta maps, or no analyze status
%   with errcode 0) has its earlier func files and status removed
%   A failed registration fails warp, anat and dwi; a failed warp block skips
%   the tfMRI tasks and the DWI series (they read the warp files). Columns
%   after errmsg: startdate, fs_version, fs_build (the recon's FreeSurfer),
%   mask_checksum (dwi also dwi_flag); then the wrapper's version columns
%
% Created:  11/15/2026 by Diliana Pecheva
% Prev Mod: 12/17/2026 by Diliana Pecheva
% Last Mod: 12/19/2026 by Don Hagler
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

outdir = []; errcode = 0; errmsg = [];
if ~mmil_check_nargs(nargin,6), return; end
startdate = datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF');

parms = check_parms(participant_id,session_id,proc_rootdir,fsurf_rootdir,analysis_rootdir,output_rootdir,varargin);

[parms,errcode,errmsg] = check_input(parms);
if errcode
  % nothing registered: the warp, anat and dwi statuses all record the error
  write_folder_status(parms,'warp',errmsg,startdate);
  write_folder_status(parms,'anat',errmsg,startdate);
  write_folder_status(parms,'dwi',errmsg,startdate);
  return;
end

% tasks auto-selection skipped: their earlier warps and statuses go
if parms.tfmri_flag
  remove_stale_tasks(parms);
end

% force: the statuses this run rewrites go first, so an interrupted run leaves no earlier success
if parms.forceflag
  fstatus = {sprintf('%s/%s_%s_desc-reg_status.tsv',parms.outdir_warp,parms.participant_id,parms.session_id),...
    sprintf('%s/%s_%s_desc-reg_status.tsv',parms.outdir_anat,parms.participant_id,parms.session_id),...
    sprintf('%s/%s_%s_desc-reg_status.tsv',parms.outdir_dwi,parms.participant_id,parms.session_id)};
  if parms.tfmri_flag
    for t = 1:length(parms.tasks)
      fstatus{end+1} = sprintf('%s/%s_%s_task-%s_desc-reg_status.tsv',parms.outdir_func,...
        parms.participant_id,parms.session_id,parms.tasks{t});
    end
  end
  for k = 1:length(fstatus)
    if exist(fstatus{k},'file')
      delete(fstatus{k});
    end
  end
end

% registration: TractQuant_reg writes its outputs in blocks and returns each block's error
%   (tfMRI and the DWI series run below)
try
  [errs,reg_new,written] = TractQuant_reg(parms.analysis_rootdir,sprintf('%s/%s',parms.participant_id,parms.session_id),...
    parms.output_rootdir,parms.atlasdir,parms.atlas_id,parms.forceflag,parms.fspath,...
    'anat_proc_dir',parms.proc_rootdir,'anat_analysis_dir',parms.analysis_rootdir,...
    'save_mat',parms.save_mat,'tfmri_flag',false,'dwi_flag',false);
catch err
  if cmig_is_resource_error(err), rethrow(err); end
  errs = struct('reg',sprintf('TractQuant_reg failed: %s',err.message));
  reg_new = false;
  written = struct();
end
% a warp newer than the tfMRI or DWI statuses was left by a run that ended before rewriting them (an
%   error or a kill): their files are from the earlier warp, so they go as after a new registration
if ~reg_new && warp_newer_than_statuses(parms)
  if parms.verbose
    fprintf('%s: warp newer than the tfMRI or DWI statuses; removing the tfMRI and DWI-series warps\n',mfilename);
  end
  reg_new = true;
end
% a folder's status is rewritten only when its blocks ran (or with an error); otherwise the earlier one is
%   left as it is, so its date stays that of the outputs (cmig_write_status procflag 0)
ran = @(names) any(cellfun(@(n) isfield(written,n) && written.(n),names));
% a new registration (a new warp) makes the earlier tfMRI and DWI-series warps stale: rewritten as with force,
%   and they and the statuses written after them go first, so an interrupted run leaves no earlier success
warp_force = parms.forceflag || reg_new;
if reg_new
  fdelete = {sprintf('%s/%s_%s_desc-reg_status.tsv',parms.outdir_dwi,parms.participant_id,parms.session_id),...
    sprintf('%s/DT_reg_%s_tfmri.mat',parms.outdir,parms.atlas_id)};
  for v = {'dwi','qmat','bvals'}
    fdelete{end+1} = sprintf('%s/%s_%s_atlas-%s_%s.mat',parms.outdir_dwi,parms.participant_id,parms.session_id,...
      lower(strtok(parms.atlas_id,'_')),v{1});
  end
  if parms.tfmri_flag
    for t = 1:length(parms.tasks)
      flist = dir(sprintf('%s/%s_%s_task-%s_*',parms.outdir_func,parms.participant_id,parms.session_id,parms.tasks{t}));
      fdelete = [fdelete,fullfile({flist.folder},{flist.name})];
    end
  end
  for k = 1:length(fdelete)
    if exist(fdelete{k},'file')
      delete(fdelete{k});
    end
  end
end
% a failed registration fails every folder
reg_errmsg = block_errmsg(errs,{'reg'});
if ~isempty(reg_errmsg)
  write_folder_status(parms,'warp',reg_errmsg,startdate);
  write_folder_status(parms,'anat',reg_errmsg,startdate);
  write_folder_status(parms,'dwi',reg_errmsg,startdate);
  errcode = 1;
  errmsg = reg_errmsg;
  fprintf('%s: ERROR: %s\n',mfilename,errmsg);
  return;
end
% otherwise each folder has the errors of its blocks
parms.status_extra.mask_checksum = read_mask_checksum(parms);
warp_errmsg = block_errmsg(errs,{'warp'});
anat_errmsg = block_errmsg(errs,{'anat','surf','aseg','aparcaseg','labels_mat'});
dwi_errmsg = block_errmsg(errs,{'dwi','fiber','labels_mat'});
% a block not run for a missing input (the fiber tract file): in the dwi status, not an error
dwi_note = [];
if isfield(errs,'notrun')
  dwi_note = errs.notrun;
end
write_folder_status(parms,'warp',warp_errmsg,startdate,[],ran({'warp'}));
write_folder_status(parms,'anat',anat_errmsg,startdate,[],ran({'anat','surf','aseg','aparcaseg'}));
% the returned errmsg names each block once (labels_mat is in both folders' statuses)
errmsg = block_errmsg(errs,{'warp','anat','surf','aseg','aparcaseg','dwi','fiber','labels_mat'});
% tfMRI and the DWI series read the warp files: not run without them
if ~isempty(warp_errmsg)
  if parms.dwi_flag
    series_errmsg = 'dwiseries: not run: warp block failed';
    dwi_errmsg = cmig_append_errmsg(dwi_errmsg,series_errmsg);
    errmsg = cmig_append_errmsg(errmsg,series_errmsg);
  end
  write_folder_status(parms,'dwi',dwi_errmsg,startdate,dwi_note,ran({'dwi','fiber'}));
  errcode = 1;
  fprintf('%s: ERROR: %s\n',mfilename,errmsg);
  return;
end

% tfMRI, per task
if parms.tfmri_flag
  % one call per task appends to the tfMRI .mat; with forceflag (and save_mat, so it is
  %   rewritten) it is cleared once here
  fname_tfmri_mat = sprintf('%s/DT_reg_%s_tfmri.mat',parms.outdir,parms.atlas_id);
  if warp_force && parms.save_mat && exist(fname_tfmri_mat,'file'), delete(fname_tfmri_mat); end
  for t = 1:length(parms.tasks)
    task = parms.tasks{t};
    startdate_task = datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF');
    task_errcode = 0; task_errmsg = [];
    % the task's files before, to tell whether this call wrote any
    task_pattern = sprintf('%s/%s_%s_task-%s_*.mat',parms.outdir_func,parms.participant_id,parms.session_id,task);
    task_before = dir(task_pattern);
    try
      % a task with nothing to warp (no betas) succeeds, with the reason as its errmsg
      task_notes = applyTractQuant_tfmri(parms.dirname_fmri,parms.fspath,parms.outdir,parms.atlasdir,parms.outdir,...
        'tasknames',{tfmri_taskname(task)},'func_proc_dir',parms.proc_rootdir,'atlas_id',parms.atlas_id,...
        'force',warp_force,'save_mat',parms.save_mat,'save_vars',true);
      task_errmsg = strjoin(task_notes,'; ');
    catch err
      if cmig_is_resource_error(err), rethrow(err); end
      task_errcode = 1; task_errmsg = sprintf('applyTractQuant_tfmri failed: %s',err.message);
      fprintf('%s: ERROR: task-%s: %s\n',mfilename,task,task_errmsg);
    end
    task_after = dir(task_pattern);
    [names_before,ib] = sort({task_before.name});
    [names_after,ia] = sort({task_after.name});
    dates_before = [task_before.datenum];
    dates_after = [task_after.datenum];
    task_ran = task_errcode || ~isequal(names_before,names_after) || ~isequal(dates_before(ib),dates_after(ia));
    % a status with an error (e.g. a resource error) is rewritten even when nothing ran
    fname_task_status = sprintf('%s/%s_%s_task-%s_desc-reg_status.tsv',parms.outdir_func,...
      parms.participant_id,parms.session_id,task);
    task_ran = task_ran || status_errcode(fname_task_status) ~= 0;
    cmig_write_status(parms.participant_id,parms.session_id,parms.outdir_func,...
      sprintf('task-%s_desc-reg',task),task_errcode,task_errmsg,parms.status_extra,startdate_task,task_ran);
    if task_errcode
      errcode = 1;
      errmsg = cmig_append_errmsg(errmsg,sprintf('task-%s: %s',task,task_errmsg));
    end
  end
end

% the DWI series (dwi_flag), in the dwi status with the DTI and RSI outputs; it runs when forced or when
%   its last file (bvals) is missing
series_ran = false;
if parms.dwi_flag
  fbvals = sprintf('%s/%s_%s_atlas-%s_bvals.mat',parms.outdir_dwi,parms.participant_id,parms.session_id,...
    lower(strtok(parms.atlas_id,'_')));
  series_ran = warp_force || ~exist(fbvals,'file');
  try
    applyTractQuant_dwi(sprintf('%s/%s/%s',parms.proc_rootdir,parms.participant_id,parms.session_id),...
      parms.output_rootdir,parms.atlasdir,parms.output_rootdir,'atlas_id',parms.atlas_id,...
      'force',warp_force,'output_org','bids','save_mat',parms.save_mat,'save_vars',true);
  catch err
    if cmig_is_resource_error(err), rethrow(err); end
    series_errmsg = sprintf('dwiseries: applyTractQuant_dwi failed: %s',err.message);
    fprintf('%s: ERROR: %s\n',mfilename,series_errmsg);
    dwi_errmsg = cmig_append_errmsg(dwi_errmsg,series_errmsg);
    errmsg = cmig_append_errmsg(errmsg,series_errmsg);
  end
end
write_folder_status(parms,'dwi',dwi_errmsg,startdate,dwi_note,ran({'dwi','fiber'}) || series_ran);
if ~isempty(errmsg)
  errcode = 1;
end

outdir = parms.outdir;
if errcode
  fprintf('%s: finished with errors: %s\n',mfilename,errmsg);
else
  fprintf('%s: finished\n',mfilename);
end

return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function parms = check_parms(participant_id,session_id,proc_rootdir,fsurf_rootdir,analysis_rootdir,output_rootdir,options)
  options = cmig_parse_deployed_args(options);
  parms = mmil_args2parms(options,{...
    'participant_id',participant_id,[],...
    'session_id',session_id,[],...
    'proc_rootdir',proc_rootdir,[],...
    'fsurf_rootdir',fsurf_rootdir,[],...
    'analysis_rootdir',analysis_rootdir,[],...
    'output_rootdir',output_rootdir,[],...
  ...
    'atlasdir',[],[],...
    'atlas_id','ABCD3_cor10',[],...
    'tasks',[],[],...
    'tfmri_flag',true,[false true],...
    'dwi_flag',false,[false true],...
    'save_mat',false,[false true],...
    'verbose',true,[false true],...
    'forceflag',false,[false true],...
  ...
    'tfmri_tasks',{'mid','sst','nback'},[],...
  });
  if isempty(parms.atlasdir)
    parms.atlasdir = fullfile(cmig_getenv('CMIG_PIPELINE_ATLASDIR'),parms.atlas_id);
  end
  if ischar(parms.tasks), parms.tasks = {parms.tasks}; end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [parms,errcode,errmsg] = check_input(parms)
  errcode = 0; errmsg = [];
  parms.outdir = sprintf('%s/%s/%s',parms.output_rootdir,parms.participant_id,parms.session_id);
  parms.outdir_warp = sprintf('%s/warp',parms.outdir);
  parms.outdir_anat = sprintf('%s/anat',parms.outdir);
  parms.outdir_dwi = sprintf('%s/dwi',parms.outdir);
  parms.outdir_func = sprintf('%s/func',parms.outdir);
  % mask_checksum is set once registered (n/a until then)
  parms.status_extra = struct('fs_version',[],'fs_build',[],'mask_checksum',[]);

  % freesurfer recon (nu, aseg, aparc+aseg, wmparc)
  [parms.fspath,parms.fs_version,parms.fs_build,parms.fs_complete_flag,errcode,errmsg] = ...
    cmig_check_bids_fsurf(parms.participant_id,parms.session_id,parms.fsurf_rootdir);
  parms.status_extra.fs_version = parms.fs_version;
  parms.status_extra.fs_build = parms.fs_build;
  if errcode
    fprintf('%s: ERROR: %s\n',mfilename,errmsg);
    return;
  end

  % dMRI analysis outputs, the ico5 surfaces and the processed T1 TractQuant_reg reads
  dwidir = sprintf('%s/%s/%s/dwi',parms.analysis_rootdir,parms.participant_id,parms.session_id);
  surfdir = sprintf('%s/%s/%s/anat',parms.analysis_rootdir,parms.participant_id,parms.session_id);
  anatdir = sprintf('%s/%s/%s/anat',parms.proc_rootdir,parms.participant_id,parms.session_id);
  required = {dwidir,'*_dticoef.nii.gz'; dwidir,'*_rsicoef.nii.gz'; anatdir,'*_T1w.nii.gz'};
  for h = {'L','R'}
    for s = {'white','pial'}
      required(end+1,:) = {surfdir,sprintf('*_hemi-%s_atlas-ico5_%s.mat',h{1},s{1})};
    end
  end
  for k = 1:size(required,1)
    if isempty(dir(fullfile(required{k,1},required{k,2})))
      errcode = 1;
      errmsg = sprintf('no %s in %s',required{k,2},required{k,1});
      fprintf('%s: ERROR: %s\n',mfilename,errmsg);
      return;
    end
  end
  if ~exist(fullfile(parms.atlasdir,sprintf('atlas_dspace_%s.h5',parms.atlas_id)),'file') && ...
     ~exist(fullfile(parms.atlasdir,sprintf('atlas_dspace_%s.mat',parms.atlas_id)),'file')
    errcode = 1;
    errmsg = sprintf('atlas_dspace_%s not found in %s',parms.atlas_id,parms.atlasdir);
    fprintf('%s: ERROR: %s\n',mfilename,errmsg);
    return;
  end

  % tfMRI tasks with func analysis maps from an analysis with errcode 0, so
  %   maps left from a failed analysis are not warped
  parms.dirname_fmri = sprintf('%s/%s/%s',parms.analysis_rootdir,parms.participant_id,parms.session_id);
  funcdir = sprintf('%s/func',parms.dirname_fmri);
  % the tasks auto-selection skips (their earlier warps are removed: remove_stale_tasks)
  parms.tasks_dropped = {};
  if isempty(parms.tasks)
    parms.tasks = {};
    for t = 1:length(parms.tfmri_tasks)
      task = parms.tfmri_tasks{t};
      if isempty(dir(sprintf('%s/*_task-%s_*_beta.nii.gz',funcdir,task)))
        parms.tasks_dropped{end+1} = task;
        continue;
      end
      fname_status = sprintf('%s/%s_%s_task-%s_desc-analyze_status.tsv',...
        funcdir,parms.participant_id,parms.session_id,task);
      if status_errcode(fname_status) ~= 0
        if parms.verbose
          fprintf('%s: task-%s has beta maps but no analyze status with errcode 0; not warped\n',...
            mfilename,task);
        end
        parms.tasks_dropped{end+1} = task;
        continue;
      end
      parms.tasks{end+1} = task;
    end
  else % only tasks with contrasts defined (abcd_set_contrasts_*)
    parms.tasks = lower(parms.tasks);
    parms.tasks = parms.tasks(ismember(parms.tasks,parms.tfmri_tasks));
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function checksum = read_mask_checksum(parms)
  % written by TractQuant_reg next to the warps
  fname = sprintf('%s/warp/%s_%s_atlas-%s_maskchecksum.mat',parms.outdir,...
    parms.participant_id,parms.session_id,lower(strtok(parms.atlas_id,'_')));
  checksum = [];
  if exist(fname,'file')
    tmp = load(fname);
    checksum = tmp.measmat;
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function remove_stale_tasks(parms)
  % the files of each task auto-selection skipped (func/{pid}_{sid}_task-{task}_*, status
  %   included) and, with any removed, the tfMRI .mat (rebuilt for the remaining tasks)
  removed = false;
  for t = 1:length(parms.tasks_dropped)
    task = parms.tasks_dropped{t};
    flist = dir(sprintf('%s/%s_%s_task-%s_*',parms.outdir_func,parms.participant_id,parms.session_id,task));
    if isempty(flist), continue; end
    if parms.verbose
      fprintf('%s: task-%s not warped; removing its %d earlier files in %s\n',...
        mfilename,task,length(flist),parms.outdir_func);
    end
    for k = 1:length(flist)
      delete(fullfile(flist(k).folder,flist(k).name));
    end
    removed = true;
  end
  fname_tfmri_mat = sprintf('%s/DT_reg_%s_tfmri.mat',parms.outdir,parms.atlas_id);
  if removed && exist(fname_tfmri_mat,'file')
    delete(fname_tfmri_mat);
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function newer = warp_newer_than_statuses(parms)
  % true when the warp (warp/..._di1vol1.mat) is newer than the DWI status or a
  %   tfMRI task status
  newer = false;
  fname_warp = sprintf('%s/%s_%s_atlas-%s_di1vol1.mat',parms.outdir_warp,parms.participant_id,...
    parms.session_id,lower(strtok(parms.atlas_id,'_')));
  if ~exist(fname_warp,'file'), return; end
  d_warp = dir(fname_warp);
  fstatus = {sprintf('%s/%s_%s_desc-reg_status.tsv',parms.outdir_dwi,parms.participant_id,parms.session_id)};
  if parms.tfmri_flag
    for t = 1:length(parms.tasks)
      fstatus{end+1} = sprintf('%s/%s_%s_task-%s_desc-reg_status.tsv',parms.outdir_func,...
        parms.participant_id,parms.session_id,parms.tasks{t});
    end
  end
  for k = 1:length(fstatus)
    if exist(fstatus{k},'file')
      d = dir(fstatus{k});
      if d.datenum < d_warp.datenum
        newer = true;
        return;
      end
    end
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function errcode = status_errcode(fname)
  % the errcode of a status file (cmig_write_status), or NaN when the file is
  %   absent or has none
  errcode = NaN;
  if ~exist(fname,'file')
    return;
  end
  lines = regexp(fileread(fname),'\r?\n','split');
  lines = lines(~cellfun(@isempty,lines));
  if length(lines) < 2
    return;
  end
  header = strsplit(lines{1},'\t','CollapseDelimiters',false);
  vals = strsplit(lines{2},'\t','CollapseDelimiters',false);
  i = find(strcmp(header,'errcode'),1);
  if isempty(i) || i > length(vals)
    return;
  end
  errcode = str2double(vals{i});
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function write_folder_status(parms,folder,errmsg,startdate,note,procflag)
  % {folder}/..._desc-reg_status.tsv: errcode 1 with errmsg, 0 without; note (a block not run for a
  %   missing input) is added to errmsg without making it an error; dwi's also has dwi_flag.
  %   procflag 0 (nothing written, no error): an existing status file is left as it is
  if nargin < 5
    note = [];
  end
  if nargin < 6 || ~isempty(errmsg)
    procflag = 1;
  end
  % a status with an error (e.g. a resource error) is rewritten even when nothing ran
  fname_status = sprintf('%s/%s_%s_desc-reg_status.tsv',parms.(['outdir_' folder]),...
    parms.participant_id,parms.session_id);
  if ~procflag && status_errcode(fname_status) ~= 0
    procflag = 1;
  end
  extra = parms.status_extra;
  if strcmp(folder,'dwi')
    extra.dwi_flag = double(parms.dwi_flag);
  end
  cmig_write_status(parms.participant_id,parms.session_id,parms.(['outdir_' folder]),'desc-reg',...
    double(~isempty(errmsg)),cmig_append_errmsg(errmsg,note),extra,startdate,procflag);
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function errmsg = block_errmsg(errs,names)
  % the errors of the named TractQuant_reg blocks, each as 'block: message'
  errmsg = [];
  for k = 1:length(names)
    if isfield(errs,names{k}) && ~isempty(errs.(names{k}))
      errmsg = cmig_append_errmsg(errmsg,sprintf('%s: %s',names{k},errs.(names{k})));
    end
  end
return;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function taskname = tfmri_taskname(task)
  % applyTractQuant_tfmri task names (abcd_set_contrasts_*)
  switch lower(task)
    case 'mid', taskname = 'MID';
    case 'sst', taskname = 'SST';
    case 'nback', taskname = 'nBack';
    otherwise, taskname = task;
  end
return;

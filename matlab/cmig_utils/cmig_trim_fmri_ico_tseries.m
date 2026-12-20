function cmig_trim_fmri_ico_tseries(varargin)
%function cmig_trim_fmri_ico_tseries([options])
%
% Purpose: trim preprocessed icosahedral surface fMRI time series
%          to a fixed number of valid (uncensored) frames per visit
%
% Optional Parameters ('key',value pairs):
%   'indir': input directory
%     {default = [pwd '/input']}
%   'instem': input file stem of preprocessed ico time series
%     {default = 'ico_tseries_prep'}
%   'outdir': output directory
%     {default = [pwd '/output']}
%   'outstem': output file stem
%     {default = 'ico_tseries_trim'}
%   'trim_ntpoints': number of valid frames to retain
%     if Inf, function returns without output
%     {default = Inf}
%   'min_ntpoints': minimum number of valid frames required to include a run
%     {default = 64}
%   'motion_radius': approximate radius of typical head (mm)
%     for calculating distance from an angle of rotation
%     {default = 50}
%   'motion_absflag': calculate motion as sum of absolute values of each component
%     otherwise, calculate square root of sum of squares
%     {default = 1}
%   'motion_nodyflag': calculate motion ignoring dy (translation in y)
%     {default = 0}
%   'motion_gradflag': calculate framewise displacements using gradient instead of diff
%     {default = 0}
%   'trim_rand_flag': [0|1] randomly select trim_ntpoints frames
%     if 0, use first N frames after censoring
%     {default = false}
%   'trim_seed': seed of the random number generator for trim_rand_flag=1
%     {default = 0}
%   'forceflag': [0|1] overwrite existing output files
%     {default = 0}
%
% Output has shape [1, ndirs, trim_ntpoints, nverts] with all frames
%   marked as uncensored (censvec = 0). Visits with fewer than
%   trim_ntpoints valid frames, in the runs with at least min_ntpoints,
%   are left as NaN.
%   motion_fd and motion_fdmat hold the kept frames' framewise displacement
%   and its components, calculated in their runs before trimming; first_frame
%   is 1 for the first frame of a run; censvec_deconv is for the kept frames
%
% Created:  06/22/2026 by Don Hagler
% Prev Mod: 12/16/2026 by Don Hagler
% Last Mod: 12/17/2026 by Don Hagler
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

parms = mmil_args2parms(varargin,{...
  'indir',[pwd '/input'],[],...
  'instem','ico_tseries_prep',[],...
  'outdir',[pwd '/output'],[],...
  'outstem','ico_tseries_trim',[],...
  'trim_ntpoints',Inf,[],...
  'min_ntpoints',64,[],...
  'motion_radius',50,[],...
  'motion_absflag',true,[false true],...
  'motion_nodyflag',false,[false true],...
  'motion_gradflag',false,[false true],...
  'trim_rand_flag',false,[false true],...
  'trim_seed',0,[0,2^32-1],...
  'forceflag',false,[false true],...
});

% parse string inputs as number, string, cell array, or numeric array
if isdeployed
  tags = fieldnames(parms);
  for t=1:length(tags)
    parms.(tags{t}) = cmig_parseval(parms.(tags{t}));
  end
end

if ~isfinite(parms.trim_ntpoints)
  fprintf('%s: trim_ntpoints is Inf, nothing to do\n',mfilename);
  return;
end

% check input file
if ~exist(parms.indir,'dir')
  error('input directory %s not found',parms.indir);
end
fname_in = sprintf('%s/%s.mat',parms.indir,parms.instem);
if ~exist(fname_in,'file')
  error('input file %s not found',fname_in);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

mmil_mkdir(parms.outdir);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

fname_out = sprintf('%s/%s.mat',parms.outdir,parms.outstem);
if ~exist(fname_out,'file') || parms.forceflag

  fprintf('%s: loading %s...\n',mfilename,fname_in);
  tic; data = load(fname_in); toc;

  nverts    = data.nverts;
  ndirs     = data.ndirs;
  trim_n    = parms.trim_ntpoints;
  nmotparms = size(data.datamat_motion,4);

  % build output struct: copy all scalar/metadata fields, replace array fields
  out = struct();
  skip_fields = {'datamat_tsdata','datamat_motion','censvec',...
    'censvec_deconv','nruns','ntpoints'};
  fns = fieldnames(data);
  for f=1:length(fns)
    fn = fns{f};
    if ~ismember(fn,skip_fields)
      out.(fn) = data.(fn);
    end
  end
  out.nruns    = 1;
  out.ntpoints = trim_n;
  % NaN-initialize; censvec=1 means censored (visit has no data by default)
  out.datamat_tsdata = NaN(1,ndirs,trim_n,nverts,'single');
  out.datamat_motion = NaN(1,ndirs,trim_n,nmotparms,'single');
  out.censvec        = ones(1,ndirs,trim_n,'single');
  out.censvec_deconv = ones(1,ndirs,trim_n,'single');
  out.motion_fd      = NaN(1,ndirs,trim_n,'single');
  out.motion_fdmat   = NaN(1,ndirs,trim_n,nmotparms,'single');
  out.first_frame    = zeros(1,ndirs,trim_n,'single');

  % seed rng once before the visit loop (only relevant when trim_rand_flag=1)
  if parms.trim_rand_flag
    rng(parms.trim_seed,'twister');
  end

  % which vertices have no NaN in each run's own frames
  [defmat,nframes_run] = cmig_check_fmri_run_data(data.datamat_tsdata,...
    data.datamat_motion);

  for d=1:ndirs

    if d==1 || mod(d,100)==0
      fprintf('%s: diri = %d of %d (now=%s)\n',...
        mfilename,d,ndirs,datestr(now,'HH:MM:SS'));
    end

    % skip visit if no valid data at all
    if ~nnz(mmil_rowvec(defmat(:,d,:,:)))
      continue;
    end

    % concatenate uncensored frames across runs
    D = [];
    M = [];
    C = []; FD = []; FDM = []; FF = [];
    for s=1:data.nruns
      if ~nnz(squeeze(defmat(s,d,:,:))), continue; end
      nf = nframes_run(s,d);
      tm = squeeze(data.datamat_tsdata(s,d,1:nf,:));  % [ntpoints, nverts]
      mm = squeeze(data.datamat_motion(s,d,1:nf,:));  % [ntpoints, nmotparms]
      cv = squeeze(data.censvec(s,d,1:nf));            % [ntpoints, 1]
      idx_valid = find(~cv);
      % exclude runs with very few valid frames, as the untrimmed correlation
      if length(idx_valid)<parms.min_ntpoints, continue; end
      D = cat(1,D,tm(idx_valid,:));
      M = cat(1,M,mm(idx_valid,:));
      % framewise displacement needs the frames in their original order
      [~,fd,~,fdmat] = mmil_motion_stats(mm,parms.motion_radius,...
        parms.motion_absflag,[],parms.motion_nodyflag,[],parms.motion_gradflag);
      cvd = squeeze(data.censvec_deconv(s,d,1:nf));
      C = cat(1,C,cvd(idx_valid));
      FD = cat(1,FD,fd(idx_valid));
      FDM = cat(1,FDM,fdmat(idx_valid,:));
      FF = cat(1,FF,idx_valid==1);
    end
    ntpoints = size(D,1);

    if ~ntpoints
      continue;
    end

    if ntpoints < trim_n
      fprintf('%s: WARNING: %d/%d : skipping because fewer than %d valid data points...\n',...
        mfilename,d,ndirs,trim_n);
      continue;
    end

    % select trim_n frames
    if parms.trim_rand_flag
      idx_trim = randperm(ntpoints);
    else
      idx_trim = 1:ntpoints;
    end
    idx_trim = idx_trim(1:trim_n);
    D = D(idx_trim,:);
    M = M(idx_trim,:);

    % store selected frames; mark all trim_n frames as uncensored
    out.datamat_tsdata(1,d,:,:) = reshape(D,[1,1,trim_n,nverts]);
    out.datamat_motion(1,d,:,:) = reshape(M,[1,1,trim_n,nmotparms]);
    out.censvec(1,d,:)          = 0;
    out.censvec_deconv(1,d,:)   = C(idx_trim);
    out.motion_fd(1,d,:)        = FD(idx_trim);
    out.motion_fdmat(1,d,:,1:size(FDM,2)) = FDM(idx_trim,:);
    out.first_frame(1,d,:)      = FF(idx_trim);

  end

  fprintf('%s: saving results to %s...\n',mfilename,fname_out);
  save(fname_out,'-struct','out','-v7');

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

return;

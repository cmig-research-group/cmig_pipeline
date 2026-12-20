function [defmat,nframes_run] = cmig_check_fmri_run_data(datamat_tsdata,datamat_motion)
%function [defmat,nframes_run] = cmig_check_fmri_run_data(datamat_tsdata,datamat_motion)
%
% Purpose: find which ROIs (or vertices) have data in each run of
%          concatenated fMRI time series, over the run's own frames
%
% Required Input:
%   datamat_tsdata: time series data, size = [nruns,ndirs,ntpoints,nroi]
%   datamat_motion: motion data, size = [nruns,ndirs,ntpoints,nmotparms]
%     a run with fewer than ntpoints frames is padded with NaN at the end
%
% Output:
%   defmat: whether each ROI has no NaN in the run's own frames
%     size = [nruns,ndirs,1,nroi]; all false for a run without frames
%   nframes_run: number of frames in each run, without the padding
%     size = [nruns,ndirs]
%
% Created:  12/16/2026 by Don Hagler
%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[nruns,ndirs,~,nroi] = size(datamat_tsdata);
defmat = false(nruns,ndirs,1,nroi);
nframes_run = zeros(nruns,ndirs);

for d=1:ndirs
  for s=1:nruns
    % the padding is the frames after the last one with motion values
    has_motion = any(isfinite(datamat_motion(s,d,:,:)),4);
    n = find(has_motion(:),1,'last');
    if isempty(n), continue; end
    nframes_run(s,d) = n;
    defmat(s,d,1,:) = isfinite(sum(datamat_tsdata(s,d,1:n,:),3));
  end
end

return;

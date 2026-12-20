function flag = cmig_is_resource_error(me)
%function flag = cmig_is_resource_error(me)
%
% Purpose: Check whether an error is a resource failure (out of memory,
%   I/O error, disk full, quota exceeded or stale file handle) rather than
%   a problem with the data
%
% Required Input:
%   me: MException, or an error message string
%
% Output:
%   flag: true for a resource error, false otherwise
%
% Notes:
%   The message patterns follow the rules rs_memory, rs_disk and rs_io in
%   parms/errors_rules.tsv (keep the two consistent)
%   (MATLAB regexp: \< and \> where the python rules have \b)
%
% Created:  11/20/2026 by Don Hagler
% Prev Mod: 11/20/2026 by Don Hagler
% Last Mod: 12/14/2026 by Don Hagler
%

flag = false;
if ~exist('me','var') || isempty(me), return; end

ids = {'MATLAB:nomem','MATLAB:array:SizeLimitExceeded'};
patterns = {...
  '[Oo]ut of [Mm]emory',...
  'MATLAB:nomem',...
  'exceeds maximum array size',...
  'MemoryError',...
  'Cannot allocate memory',...
  '[Cc]an.t malloc',...
  'Memory allocation .* fails',...
  'std::bad_alloc',...
  'oom[-_ ]kill',...
  '\<Killed\>',...
  '\<exit (status |code )?137\>',...
  'No space left on device',...
  'Disk quota exceeded',...
  '\[Errno (28|122)\]',...
  'Input/output error',...
  'Stale file handle',...
  '\[Errno (5|116)\]'};

if isa(me,'MException')
  if ismember(me.identifier,ids)
    flag = true;
    return;
  end
  msg = me.message;
elseif ischar(me)
  msg = me;
else
  return;
end
if any(~cellfun(@isempty,regexp(msg,patterns,'once')))
  flag = true;
end

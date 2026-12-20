function fname = TractQuant_bids_file(dirname, pattern, required)
% TRACTQUANT_BIDS_FILE  First file in dirname matching pattern, '' if none.
%   fname = TractQuant_bids_file(dirname, pattern, required)
%   required: error if no match (default true)
if nargin < 3, required = true; end
flist = dir(fullfile(dirname, pattern));
if isempty(flist)
    if required
        error('No %s in %s', pattern, dirname);
    end
    fname = '';
    return
end
fname = fullfile(flist(1).folder, flist(1).name);
end

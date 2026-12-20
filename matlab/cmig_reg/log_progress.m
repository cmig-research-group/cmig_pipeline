function log_progress(fname, fmt, varargin)
% Print to stdout and append one line to a progress log, closing the file on
% every call so the line reaches disk immediately. The diary buffers and can
% lag by hours, which hides progress during long runs.
%
% Inputs:
%   fname - path to the progress log; the line is only printed if empty
%   fmt   - printf-style format, followed by its arguments

	msg = sprintf(fmt, varargin{:});
	fprintf(1, '%s', msg);
	if isempty(fname)
		return;
	end
	fid = fopen(fname, 'a');
	if fid ~= -1
		fprintf(fid, '%s', msg);
		fclose(fid);
	end
end

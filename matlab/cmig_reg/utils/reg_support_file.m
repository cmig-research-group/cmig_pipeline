function fname = reg_support_file(subdir, name)
% REG_SUPPORT_FILE  Full path of a support file in cmig_pipeline_dev or atlas.
%   fname = reg_support_file(subdir, name), e.g. reg_support_file('REG_TractQuant', 'ico5_faces.mat')
%   Looks in $CMIG_PIPELINE_DIR/parms/<subdir>, then <repo>/parms/<subdir> (this file in
%   matlab/cmig_reg/utils), then atlas's support_files (this file in registration/utils).
here = fileparts(mfilename('fullpath'));
candidates = {fullfile(here, '..', '..', '..', 'parms', subdir, name), ...
              fullfile(here, '..', '..', 'support_files', name)};
if ~isempty(getenv('CMIG_PIPELINE_DIR'))
    candidates = [{fullfile(getenv('CMIG_PIPELINE_DIR'), 'parms', subdir, name)}, candidates];
end
for i = 1:numel(candidates)
    if exist(candidates{i}, 'file')
        fname = candidates{i};
        return;
    end
end
error('%s: %s not found in: %s', mfilename, name, strjoin(candidates, ', '));
end

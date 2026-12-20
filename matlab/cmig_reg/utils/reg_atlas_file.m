function fname = reg_atlas_file(dirname_atlas, name)
% REG_ATLAS_FILE  Full path of an atlas companion file (e.g. ABCD_synth_lookup.mat).
%   fname = reg_atlas_file(dirname_atlas, name)
%   The copy in dirname_atlas if there is one, else the support file
%   (reg_support_file('REG_TractQuant', name)).
fname = fullfile(dirname_atlas, name);
if ~exist(fname, 'file')
    fname = reg_support_file('REG_TractQuant', name);
end
end

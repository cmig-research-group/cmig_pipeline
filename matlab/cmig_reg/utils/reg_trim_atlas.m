function reg_trim_atlas(fname_in, fname_out)
% REG_TRIM_ATLAS  The TractQuant atlas trimmed to the atlas_dspace fields the reg code reads.
%   reg_trim_atlas(fname_in, fname_out)
%   fname_in: full atlas file (atlas_dspace_<atlas_id>.mat, e.g. ABCD3_cor10)
%   fname_out: trimmed file (MAT v7.3), for the TractQuant atlas release asset
%   The kept fields are copied unchanged. The age-dependent atlas fields (wtstructs) are dropped,
%   so a trimmed atlas serves only the fixed atlases (ABCD3).
keep = {'M_atl', 'vol_mask_aseg', 'muvols', 'muvols_T1', 'muvols_b0', 'muvols_MF', 'muvols_wm', 'muvols_gm', ...
    'muvols_gm_new', 'indlist_aseg', 'indlist_aparcaseg', 'indlist_fiber', 'indlist_wmparc', ...
    'filist_aseg', 'filist_aparcaseg', 'filist_fiber', 'filist_wmparc'};
tmp = load(fname_in, 'atlas_dspace'); A = tmp.atlas_dspace; clear tmp
missing = setdiff(keep, fieldnames(A));
if ~isempty(missing), error('%s: %s lacks %s', mfilename, fname_in, strjoin(missing, ' ')); end
fprintf('%s: dropping %s\n', mfilename, strjoin(setdiff(fieldnames(A), keep)', ' '));
atlas_dspace = rmfield(A, setdiff(fieldnames(A), keep)); %#ok<NASGU>
save(fname_out, 'atlas_dspace', '-v7.3');
end

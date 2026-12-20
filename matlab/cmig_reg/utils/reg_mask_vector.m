function v = reg_mask_vector(vol, ivec_mask)
% REG_MASK_VECTOR  Subsample a reg-space volume and keep the atlas-mask voxels.
%   v = reg_mask_vector(vol, ivec_mask)
%   vol: [nx ny nz] or [nx ny nz nframes]; ivec_mask: linear indices into the subsampled
%   grid, find(subsample_volume(atlas_dspace.vol_mask_aseg) >= 0.5).
%   v: single [nframes x numel(ivec_mask)], one row per frame (a row for a 3-D volume),
%   the voxels concatData_parallel's mask_vectorize keeps.
vol_sub = subsample_volume(vol);
nframes = size(vol_sub, 4);
v = zeros(nframes, numel(ivec_mask), 'single');
for fi = 1:nframes
    vol_tmp = vol_sub(:,:,:,fi);
    v(fi,:) = vol_tmp(ivec_mask);
end
end

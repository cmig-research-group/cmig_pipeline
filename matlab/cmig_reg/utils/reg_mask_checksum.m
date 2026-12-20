function checksum = reg_mask_checksum(ivec_mask)
% REG_MASK_CHECKSUM  Short fingerprint of the atlas mask behind the masked per-variable files.
%   checksum = reg_mask_checksum(ivec_mask)
%   ivec_mask: linear indices of the mask voxels on the subsampled atlas grid.
%   checksum: '<nvox>-<h1>-<h2>', h1 = sum(i) and h2 = sum(k*i_k), both mod 2^31-1
%   (k = 1..nvox); position-weighted, so a shifted mask with the same count differs.
p = 2^31 - 1;
v = double(ivec_mask(:));
n = numel(v);
h1 = mod(sum(v), p);
h2 = mod(sum(mod(v .* (1:n)', p)), p);
checksum = sprintf('%d-%d-%d', n, h1, h2);
end

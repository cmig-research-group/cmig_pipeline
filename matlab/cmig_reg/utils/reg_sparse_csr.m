function S = reg_sparse_csr(vols_sparse, labels)
% REG_SPARSE_CSR  Pack a cell array of mat2sparse structs into flat CSR arrays.
%   S = reg_sparse_csr(vols_sparse, labels)
%   vols_sparse: 1 x nlabels cell of mat2sparse structs (dims, ivec, s), [] for absent labels;
%   labels: the label number of each cell.
%   S.values (single), S.ivec (uint32, 1-based linear index into S.dims), S.ptr (uint64,
%   nlabels+1; label k is entries ptr(k)+1:ptr(k+1)), S.labels, S.dims.
%   Non-finite values (voxels outside the warped field of view) are dropped.
n = numel(vols_sparse);
counts = zeros(1, n);
keep = cell(1, n);
dims = [];
for k = 1:n
    if ~isempty(vols_sparse{k})
        keep{k} = isfinite(vols_sparse{k}.s(:));
        counts(k) = nnz(keep{k});
        if isempty(dims), dims = vols_sparse{k}.dims; end
    end
end
ptr = uint64([0 cumsum(counts)]);
values = zeros(ptr(end), 1, 'single');
ivec = zeros(ptr(end), 1, 'uint32');
for k = find(counts > 0)
    values(ptr(k)+1:ptr(k+1)) = vols_sparse{k}.s(keep{k});
    ivec(ptr(k)+1:ptr(k+1)) = vols_sparse{k}.ivec(keep{k});
end
S = struct('values', values, 'ivec', ivec, 'ptr', ptr, 'labels', labels(:)', 'dims', dims);
end

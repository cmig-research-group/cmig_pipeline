function DTcalc = TractQuant_bids_dti(dwi_dir)
% TRACTQUANT_BIDS_DTI  DTcalc struct, as in an MMPS *_meas.mat, from the NIfTI DTI outputs.
%   DTcalc = TractQuant_bids_dti(dwi_dir)
%   dwi_dir: session dwi/ folder of cmig_analyze_bids_dwi
%   DTcalc.M: vox2ras (1-based, as niftiread_amd); DTcalc.DTmeas fields:
%     volT [x y z 3 3] tensor, volE [x y z 3] eigenvalues (descending),
%     volV [x y z 3 3] (volV(:,:,:,k,:) = k-th eigenvector), volFA, volb0
[coef, M] = niftiread_amd(TractQuant_bids_file(dwi_dir, '*_dticoef.nii.gz'));
coef = double(coef);
volsz = size(coef);
volsz = volsz(1:3);

% tensor from frames Dxx Dyy Dzz Dxy Dxz Dyz (dticoef.json)
ij = [1 1; 2 2; 3 3; 1 2; 1 3; 2 3];
volT = zeros([volsz 3 3]);
for k = 1:6
    volT(:,:,:,ij(k,1),ij(k,2)) = coef(:,:,:,k);
    volT(:,:,:,ij(k,2),ij(k,1)) = coef(:,:,:,k);
end

% eigen-decomposition in voxels with a fitted tensor
Tm = reshape(volT, [], 3, 3);
Em = zeros(size(Tm,1), 3);
Vm = zeros(size(Tm,1), 3, 3);
for i = find(any(coef(:,:,:,1:6) ~= 0, 4))'
    [vecs, vals] = eig(reshape(Tm(i,:,:), 3, 3));
    [vals, order] = sort(diag(vals), 'descend');
    Em(i,:) = vals;
    Vm(i,:,:) = vecs(:,order)';
end

DTcalc.M = M;
DTcalc.DTmeas.volT = volT;
DTcalc.DTmeas.volE = reshape(Em, [volsz 3]);
DTcalc.DTmeas.volV = reshape(Vm, [volsz 3 3]);
DTcalc.DTmeas.volFA = double(niftiread(TractQuant_bids_file(dwi_dir, '*_dtiFA.nii.gz')));
DTcalc.DTmeas.volb0 = single(niftiread(TractQuant_bids_file(dwi_dir, '*_dtib0.nii.gz')));
end

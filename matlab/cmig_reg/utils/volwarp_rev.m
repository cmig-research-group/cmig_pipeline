function vol_out = volwarp_rev(vol_source,vol_target,M_reg,D,method)

if ~exist('method','var')
  method = 'linear';
elseif isnumeric(method)
  switch method
    case 0, method='nearest';
    case 1, method='linear';
    case 2, method='cubic';
  end
end

dims_source = size(vol_source.imgs); dims_source(4) = size(vol_source.imgs,4);
dims_target = size(vol_target.imgs); dims_target(4) = size(vol_target.imgs,4);
[I2 I1 I3] = meshgrid(1:dims_target(2),1:dims_target(1),1:dims_target(3));
idxmat = [I1(:) I2(:) I3(:) ones(size(I1(:)))];
coordmat = idxmat*vol_target.Mvxl2lph';
if ~isempty(M_reg)
  coordmat = coordmat*inv(M_reg)';
end
idxmat = coordmat*inv(vol_source.Mvxl2lph)';
if ~isempty(D)
  D_source = cat(2,interp3(D(:,:,:,1),idxmat(:,2),idxmat(:,1),idxmat(:,3)),interp3(D(:,:,:,2),idxmat(:,2),idxmat(:,1),idxmat(:,3)),interp3(D(:,:,:,3),idxmat(:,2),idxmat(:,1),idxmat(:,3)));;
  idxmat(:,1:3) = idxmat(:,1:3) + [D_source(:,2) D_source(:,1) D_source(:,3)]; % Should the D vectors be transformed by M)reg(1:3,1:3)?
end
vol_out = vol_target;
vol_out.imgs = NaN([dims_target(1:3) dims_source(4)]);
for fi = 1:dims_source(4)
  vol_out.imgs(:,:,:,fi) = reshape(interp3(vol_source.imgs(:,:,:,fi),idxmat(:,2),idxmat(:,1),idxmat(:,3),method),dims_target(1:3));
end


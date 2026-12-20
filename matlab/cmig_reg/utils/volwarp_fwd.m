function vol_out = volwarp_fwd(vol_source,vol_target,M_reg,D,method)

if ~exist('method','var')
  method = 'linear';
elseif isnumeric(method)
  switch method
    case 0, method='nearest';
    case 1, method='linear';
    case 2, method='cubic';
  end
end

dims_source = size(vol_source.imgs); dims_source(4) = size(vol_source.imgs,4); dims_source(5) = size(vol_source.imgs,5);
dims_target = size(vol_target.imgs); dims_target(4) = size(vol_target.imgs,4); dims_target(5) = size(vol_target.imgs,5);
[I2 I1 I3] = meshgrid(1:dims_target(2),1:dims_target(1),1:dims_target(3));
idxmat = [I1(:) I2(:) I3(:) ones(size(I1(:)))];
if ~isempty(D)
  idxmat(:,1:3) = idxmat(:,1:3) + [colvec(D(:,:,:,2)) colvec(D(:,:,:,1)) colvec(D(:,:,:,3))];
end
coordmat = idxmat*vol_target.Mvxl2lph';
if ~isempty(M_reg)
  coordmat = coordmat*M_reg';
end
idxmat = coordmat*inv(vol_source.Mvxl2lph)'; % Mvxl2lph is ordered column,row,slice
vol_out = vol_target; 
vol_out.imgs = NaN([dims_target(1:3) dims_source(4) dims_source(5)]);
for fi4 = 1:dims_source(4)
  for fi5 = 1:dims_source(5)
    vol_out.imgs(:,:,:,fi4,fi5) = reshape(interp3(vol_source.imgs(:,:,:,fi4,fi5),idxmat(:,2),idxmat(:,1),idxmat(:,3),method),dims_target(1:3));
  end
end


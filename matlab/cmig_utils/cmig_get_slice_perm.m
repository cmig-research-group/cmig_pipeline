function [perm,errcode,errmsg] = cmig_get_slice_perm(scan_info,M)
%function [perm,errcode,errmsg] = cmig_get_slice_perm(scan_info,M)
%
% Purpose: voxel axis permutation that puts the acquisition slice axis third
%
% Required Input:
%   scan_info: struct from the BIDS json sidecar, with
%     ImageOrientationPatientDICOM (DICOM row and column direction cosines)
%   M: vox2ras matrix of the volume
%
% Output:
%   perm: permutation of [1,2,3]; perm(3) is the voxel axis nearest the
%     slice normal; [1,2,3] if the slice axis is already third
%   errcode: 1 if ImageOrientationPatientDICOM is missing
%   errmsg: error message string (empty if no error)
%
% Created:  12/18/2026 by Don Hagler
% Last Mod: 12/18/2026 by Don Hagler
%

perm = [1,2,3];
errcode = 0; errmsg = [];
iop = mmil_getfield(scan_info,'ImageOrientationPatientDICOM',[]);
if numel(iop)~=6
  errcode = 1;
  errmsg = 'missing ImageOrientationPatientDICOM necessary for grad unwarp';
  return;
end
% slice normal in LPS
snorm = cross(iop(1:3),iop(4:6));
% voxel axes in LPS (M is vox2ras)
V = diag([-1,-1,1]) * M(1:3,1:3);
V = bsxfun(@rdivide,V,sqrt(sum(V.^2,1)));
[~,k] = max(abs(snorm(:)'*V));
perm = [setdiff(1:3,k),k];

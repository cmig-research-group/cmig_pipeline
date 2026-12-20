function [vol_JA_reg, vol_jac, vol_jac_rev] = reg_jacobian(di1vol1, di2vol1, di3vol1, di1vol1_rev, di2vol1_rev, di3vol1_rev)
% REG_JACOBIAN  Log Jacobian of the TractQuant non-linear warp, in reg space.
%   [vol_JA_reg, vol_jac, vol_jac_rev] = reg_jacobian(di1vol1, di2vol1, di3vol1, di1vol1_rev, di2vol1_rev, di3vol1_rev)
%   di*vol1: forward displacement fields; di*vol1_rev: reverse ones (backwards2forwards).
%   vol_jac, vol_jac_rev: Jacobian determinants of the forward and reverse fields.
%   vol_JA_reg: (log J_fwd - log J_rev warped to reg) / 2, determinants floored at 0.1.
vol_jac = jacobian(di1vol1, di2vol1, di3vol1);
vol_jac_rev = jacobian(di1vol1_rev, di2vol1_rev, di3vol1_rev);
vol_jac_rev_reg = movepixels(vol_jac_rev, di1vol1, di2vol1, di3vol1, 1);
vol_JA_reg = (log(max(1e-1, vol_jac)) - log(max(1e-1, vol_jac_rev_reg)))/2;
end

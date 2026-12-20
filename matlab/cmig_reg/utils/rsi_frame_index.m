function idx = rsi_frame_index(SH_order, comp, l)
% Frame indices of compartment comp, SH degree l, in an RSI fit whose
% compartments have SH orders SH_order (e.g. [4 4 0]); frames ordered by
% compartment, then l = 0,2,..,L, then m = -l..+l. Empty if l > SH_order(comp).
if l > SH_order(comp)
    idx = [];
    return;
end
nper = (SH_order+1).*(SH_order+2)/2;
idx = sum(nper(1:comp-1)) + l*(l-1)/2 + (1:2*l+1);

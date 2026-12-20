function [idx_T, idx_I, idx_D, idx_res, idx_hin, idx_free, idx_flow] = shIndices(SH_order, varargin)
    % find SH coeff indices for RSI measures
    % idx_T     all indices of a given compartment 
    % idx_I     indices of the isotropic coefficients of a given
    %           compartment 
    % idx_D     indices of the directional coefficients of a given
    %           compartment
    % idx_res   index denoting restricted compartment  
    % idx_hin   index denoting hindered compartment  
    % idx_free  index denoting free compartment
    % idx_flow  index denoting flow compartment

    p = inputParser; 
    addRequired(p, 'SH_order', @(x) isnumeric(x));
    % add optional 
    addParameter(p, 'compname', [], @(x) ischar(x) || iscell(x));

    parse(p, SH_order, varargin{:});
    SH_order = p.Results.SH_order; 
    compname = p.Results.compname; 

    ncomp = length(SH_order);
    ns = length(find(SH_order));
    ns_idx = find(SH_order);
    ni = length(find(SH_order==0));
    ni_idx = find(SH_order==0);
    npf = (SH_order+1).*(SH_order+2)/2;
    for f=1:ncomp
        if f>1
            fprev = 1:f-1;
            for j=1:length(fprev)
                npfprev(j) = (SH_order(j).^2 + SH_order(j) + 2)./2 + SH_order(j);
            end
            npfprev = sum(npfprev);
            ind_FOD{f} = npfprev+1:npfprev+npf(f);
        else
            ind_FOD{f} = 1:npf(f);
        end
    end
    ovec = [];
    for k=1:length(SH_order)
        for l = 0:2:SH_order(k)
            for m = -l:l
                ovec = cat(2,ovec,l);
            end
        end
    end
    for i=1:ncomp
        idx_T{i} = ind_FOD{i};
        idx_I{i} = intersect(idx_T{i}, find(ovec==0));
        idx_D{i} = intersect(idx_T{i}, find(ovec));
    end
    idx_res = find(strcmp(compname, 'res'));
    idx_hin = find(strcmp(compname, 'hin'));
    idx_free = find(strcmp(compname, 'free'));
    idx_flow = find(strcmp(compname, 'flow'));
end

function vol_meas = calcRSI(vol_MF, meas, varargin)
    
    % vol_MF: SH coeffs volume 
    % meas  : RSI measures you want to generate eg, RNI, RND, HNT, FNI etc 
    % SH_order: Spherical Harmonic order of each compartment 
    % compname: name of each compartment, needs to be one of {'res' 'hin' 'free' 'flow'}

    p = inputParser;
    addParameter(p, 'SH_order', [4 4 0]); 
    addParameter(p, 'compname', {'res' 'hin' 'free'});

    parse(p, varargin{:});
    SH_order = p.Results.SH_order;
    compname = p.Results.compname;
    if ~iscell(meas)
        meas = {meas};
    end

    ncomp = length(SH_order); 
    if ncomp ~= length(compname)
        error('Number of compartments in SH_order and compname must match');
    end
    
    % SH coeff indices for RSI measures 
    [idx_T, idx_I, idx_D, idx_res, idx_hin, idx_free, idx_flow] = shIndices(SH_order, 'compname', compname);
    
    for mi=1:length(meas)
        meas_tmp = meas{mi};
        switch meas_tmp
	    	case 'RI'
	    		vol = vol_MF(:,:,:,idx_I{idx_res});
	    	case 'RD'
	    		vol = sqrt(sum(vol_MF(:,:,:,idx_D{idx_res}).^2,4));
	    	case 'RT'
	    		vol = sqrt(sum(vol_MF(:,:,:,idx_T{idx_res}).^2,4));
	    	case 'RIF'
	    		num = vol_MF(:,:,:,idx_I{idx_res});
	    		denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_res}).^2,4));
	    		vol = num./max(denom, eps);
	    	case 'RDF'
	    		num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_res}).^2,4));
	    		denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_res}).^2,4));
	    		vol = num./max(denom, eps);
	    	case 'RNI'
	    		num = vol_MF(:,:,:,idx_I{idx_res});
	    		denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
	    		vol = num./max(denom, eps);
	    	case 'RND'
	    		num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_res}).^2,4));
	    		denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
	    		vol = num./max(denom, eps);
	    	case 'RNT'
	    		num = sqrt(sum(vol_MF(:,:,:,idx_T{idx_res}).^2,4));
	    		denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
	    		vol = num./max(denom,eps);
	    	case 'HI'
                    vol = vol_MF(:,:,:,idx_I{idx_hin});
            case 'HD'
                    vol = sqrt(sum(vol_MF(:,:,:,idx_D{idx_hin}).^2,4));
            case 'HT'
                    vol = sqrt(sum(vol_MF(:,:,:,idx_T{idx_hin}).^2,4));
            case 'HIF'
                    num = vol_MF(:,:,:,idx_I{idx_hin});
                    denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_hin}).^2,4));
                    vol = num./max(denom, eps);
            case 'HDF'
                    num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_hin}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_hin}).^2,4));
                    vol = num./max(denom, eps);
            case 'HNI'
                    num = vol_MF(:,:,:,idx_I{idx_hin});
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);
            case 'HND'
                    num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_hin}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);
            case 'HNT'
                    num = sqrt(sum(vol_MF(:,:,:,idx_T{idx_hin}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);
	    	case 'FI'
                    vol = vol_MF(:,:,:,idx_I{idx_free});
            case 'FD'
                    vol = sqrt(sum(vol_MF(:,:,:,idx_D{idx_free}).^2,4));
            case 'FT'
                    vol = sqrt(sum(vol_MF(:,:,:,idx_T{idx_free}).^2,4));
            case 'FIF'
                    num = vol_MF(:,:,:,idx_I{idx_free});
                    denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_free}).^2,4));
                    vol = num./max(denom, eps);
            case 'FDF'
                    num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_free}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,idx_T{idx_free}).^2,4));
                    vol = num./max(denom, eps);
            case 'FNI'
                    num = vol_MF(:,:,:,idx_I{idx_free});
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);
            case 'FND'
                    num = sqrt(sum(vol_MF(:,:,:,idx_D{idx_free}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);
            case 'FNT'
                    num = sqrt(sum(vol_MF(:,:,:,idx_T{idx_free}).^2,4));
                    denom = sqrt(sum(vol_MF(:,:,:,:).^2,4));
                    vol = num./max(denom, eps);	
            case 'MF'
                    vol = vol_MF;	
	    end	
        vol_meas{mi} = vol;
    end 
end 



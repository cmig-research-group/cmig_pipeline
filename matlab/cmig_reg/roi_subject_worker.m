function [idxc, errmsg, warnmsg] = roi_subject_worker(dirname, dirname_reg, atlas_id, roi_name, indlist, s_thresh)
% Reduce one subject to the voxel indices at or above s_thresh for each ROI.
% Returns a cell of uint32 index lists (empty where the ROI has no data) and a
% message describing any load failure.
	idxc = cell(length(indlist),1);
	errmsg = '';
	warnmsg = '';
	lastwarn('');
	varname = ['vols_' roi_name '_reg_sparse'];
	fname_reg_labels = sprintf('%s/%s/DT_reg_%s_labels.mat', dirname_reg, dirname, atlas_id);
	% TractQuant_reg's per-variable CSR file where there is one (written by every run), else the labels .mat
	if strcmp(roi_name, 'fiber'), modality = 'dwi'; else, modality = 'anat'; end
	fname_csr = sprintf('%s/%s/%s/%s_atlas-%s_desc-%s_roi.mat', dirname_reg, dirname, modality, ...
		strrep(dirname, '/', '_'), lower(strtok(atlas_id, '_')), roi_name);
	try
		if ~exist(fname_csr, 'file')
			S = load(fname_reg_labels, varname);
			v = S.(varname);
			if contains(roi_name, 'aseg')
				v = v(indlist);
			end
			for r = 1:length(indlist)
				if r > numel(v) || isempty(v{r}) || ~isstruct(v{r})
					continue;
				end
				idxc{r} = uint32(v{r}.ivec(v{r}.s >= s_thresh));
			end
		else % CSR arrays, label k = entries ptr(k)+1:ptr(k+1)
			S = load(fname_csr);
			for r = 1:length(indlist)
				if contains(roi_name, 'aseg') % indlist holds label codes; fiber cells are in label order
					k = find(S.labels == indlist(r), 1);
				else
					k = r;
				end
				if isempty(k) || k > numel(S.ptr)-1 || S.ptr(k+1) == S.ptr(k)
					continue;
				end
				seg = double(S.ptr(k))+1:double(S.ptr(k+1));
				idxc{r} = uint32(S.ivec(seg(S.values(seg) >= s_thresh)));
			end
		end
	catch ME
		% 'extended' keeps the stack so the failing line is identifiable; the
		% message alone cannot distinguish a failed load from a failed copy.
		errmsg = getReport(ME, 'extended', 'hyperlinks', 'off');
	end
	[wmsg, wid] = lastwarn;
	if ~isempty(wmsg)
		warnmsg = sprintf('%s [%s]', wmsg, wid);
	end
end

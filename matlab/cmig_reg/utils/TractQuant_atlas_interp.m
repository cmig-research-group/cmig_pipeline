function res = TractQuant_atlas_interp(atlas_dspace,volname,sexilist,age)

tmp = getfield(atlas_dspace,volname);
res_sum = 0;
for sexi = sexilist
  wvec = interp1(atlas_dspace.wtstructs{sexi}.agevec_pred,atlas_dspace.wtstructs{sexi}.M_pred,age,'linear','extrap');
  if iscell(tmp{sexi})
    res_tmp = 0;
    for j = 1:length(wvec)
      res_tmp = res_tmp + wvec(j)*tmp{sexi}{j};
    end
  else
    res_tmp = tmp{sexi};
  end
  res_sum = res_sum + res_tmp;
end
res = res_sum/length(sexilist);;

res(~isfinite(res)) = 0;


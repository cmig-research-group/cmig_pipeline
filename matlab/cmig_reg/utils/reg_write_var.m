function written = reg_write_var(fname, S, forceflag)
% REG_WRITE_VAR  Write one per-variable registration output file (MAT v7.3).
%   written = reg_write_var(fname, S, forceflag)
%   fname: output .mat; S: struct whose fields are saved as the file's variables
%   (e.g. struct('measmat', v)); forceflag: overwrite an existing file.
%   Saved to <fname>.tmp and renamed, so fname exists only when complete.
%   written: false when fname existed and forceflag is false, or when every field of S is
%   empty (not written: h5read of an empty v7.3 variable returns its dims, not []).
written = false;
if all(structfun(@isempty, S)) || (exist(fname, 'file') && ~forceflag)
    return;
end
outdir = fileparts(fname);
if ~isempty(outdir) && ~exist(outdir, 'dir')
    mkdir(outdir);
end
fname_tmp = [fname '.tmp'];
save(fname_tmp, '-struct', 'S', '-v7.3');
movefile(fname_tmp, fname, 'f');
written = true;
end

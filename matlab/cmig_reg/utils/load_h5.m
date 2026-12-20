function out = load_h5(fname, varargin)
% LOAD_H5  Load variables from an HDF5 file written by save_h5.
%
%   S    = load_h5(fname)                    load all top-level variables → struct
%   data = load_h5(fname, 'varname')         load one variable → value directly
%   S    = load_h5(fname, 'v1', 'v2', ...)   load named variables → struct

if ~exist(fname, 'file')
    error('load_h5: file not found: %s', fname);
end

if isempty(varargin)
    info  = h5info(fname, '/');
    gnames = arrayfun(@(g) leaf_name(g.Name), info.Groups,   'UniformOutput', false);
    dnames = arrayfun(@(d) leaf_name(d.Name), info.Datasets, 'UniformOutput', false);
    names  = [gnames(:); dnames(:)];
    out = struct();
    for i = 1:numel(names)
        out.(names{i}) = read_item(fname, ['/' names{i}]);
    end
elseif numel(varargin) == 1
    out = read_item(fname, ['/' varargin{1}]);
else
    out = struct();
    for i = 1:numel(varargin)
        out.(varargin{i}) = read_item(fname, ['/' varargin{i}]);
    end
end
end

% -------------------------------------------------------------------------
function data = read_item(fname, path)
try
    cls = char(h5readatt(fname, path, '_matlab_class'));
catch
    cls = '';
end

switch cls
    case {'double','single','int8','int16','int32','int64','uint8','uint16','uint32','uint64'}
        data = read_numeric(fname, path, cls);
    case 'logical'
        data = read_logical(fname, path);
    case 'char'
        data = char(h5read(fname, path));
    case 'string'
        data = h5read(fname, path);
    case 'struct'
        data = read_struct(fname, path);
    case 'cell'
        data = read_cell(fname, path);
    case 'cell_str'
        raw  = h5read(fname, path);
        sz   = reshape(h5readatt(fname, path, '_matlab_size'), 1, []);
        data = reshape(cellstr(raw), sz);
    otherwise
        warning('load_h5: no _matlab_class at %s — attempting raw h5read.', path);
        data = h5read(fname, path);
end
end

% -------------------------------------------------------------------------
function data = read_numeric(fname, path, cls)
try
    is_empty = logical(h5readatt(fname, path, '_matlab_empty'));
catch
    is_empty = false;
end
if is_empty
    sz   = reshape(h5readatt(fname, path, '_matlab_size'), 1, []);
    data = cast(zeros(sz), cls);
else
    data = cast(h5read(fname, path), cls);
end
end

% -------------------------------------------------------------------------
function data = read_logical(fname, path)
try
    is_empty = logical(h5readatt(fname, path, '_matlab_empty'));
catch
    is_empty = false;
end
if is_empty
    sz   = reshape(h5readatt(fname, path, '_matlab_size'), 1, []);
    data = false(sz);
else
    data = logical(h5read(fname, path));
end
end

% -------------------------------------------------------------------------
function data = read_struct(fname, path)
info = h5info(fname, path);
data = struct();
for i = 1:numel(info.Groups)
    name        = leaf_name(info.Groups(i).Name);
    data.(name) = read_item(fname, [path '/' name]);
end
for i = 1:numel(info.Datasets)
    name        = leaf_name(info.Datasets(i).Name);
    data.(name) = read_item(fname, [path '/' name]);
end
end

% -------------------------------------------------------------------------
function data = read_cell(fname, path)
sz   = reshape(h5readatt(fname, path, '_matlab_size'), 1, []);
n    = prod(sz);
data = cell(sz);
for i = 1:n
    data{i} = read_item(fname, sprintf('%s/_%d', path, i));
end
end

% -------------------------------------------------------------------------
function name = leaf_name(path)
parts = strsplit(path, '/');
name  = parts{end};
end

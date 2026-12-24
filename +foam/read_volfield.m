function v = read_volfield(fname)
%READ_VOLFIELD  Read an OpenFOAM ASCII volume field internalField.
%
%   v = foam.read_volfield(path) returns [N x C], with C = 1 for a
%   volScalarField, 3 for a volVectorField and 6 for a volSymmTensorField.
%   OpenFOAM's symmTensor component order is (xx xy xz yy yz zz), which is NOT
%   the Voigt order (11 22 33 12 13 23) used everywhere in matlab/+model, so
%   the caller must reorder - foam.read_case does that.
%
%   Handles both "uniform <value>" and "nonuniform List<T> N ( ... )". The case
%   must be written with writeFormat ascii and writeCompression off; binary or
%   gzipped output errors out rather than being silently misread.
%
%   Why not use a VTK export: the sampling would interpolate, and the whole
%   point of the one-cell-thick duct mesh is that the internal field IS the
%   cross-plane solution, so it can be compared with the DNS point for point.

if ~isfile(fname)
    error('foam:missingField', 'Field file not found: %s', fname);
end
if endsWith(fname, '.gz')
    error('foam:compressed', ...
        ['%s is gzipped. Set writeCompression off in controlDict and rerun; ' ...
         'silently skipping compressed output would lose the field.'], fname);
end

txt = fileread(fname);
if contains(extractBefore(txt, min(2000, strlength(txt))), 'format') && ...
   contains(extractBefore(txt, min(2000, strlength(txt))), 'binary')
    error('foam:binary', ...
        '%s is a binary field. Set writeFormat ascii in controlDict.', fname);
end

i0 = strfind(txt, 'internalField');
if isempty(i0)
    error('foam:noInternalField', 'No internalField entry in %s', fname);
end
body = txt(i0(1):end);

% ---- uniform ---------------------------------------------------------
tok = regexp(body, '^internalField\s+uniform\s+([^;]+);', 'tokens', 'once');
if ~isempty(tok)
    v = local_scan(tok{1});
    v = v(:).';                      % single row; caller replicates if needed
    return
end

% ---- nonuniform ------------------------------------------------------
tok = regexp(body, ...
    'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)?\s*\(', 'tokens', 'once');
if isempty(tok)
    error('foam:unparsed', 'Could not parse internalField in %s', fname);
end
kind = tok{1};
switch kind
    case 'scalar',     nc = 1;
    case 'vector',     nc = 3;
    case 'symmTensor', nc = 6;
    case 'tensor',     nc = 9;
    otherwise, error('foam:kind', 'Unsupported field type List<%s>', kind);
end

% Take everything from the opening '(' of the list to its matching ')'. The
% component tuples are themselves parenthesised, so a plain search for the
% next ')' would stop at the first entry.
op = strfind(body, '(');
op = op(find(op > regexp(body, 'List<', 'once'), 1));
depth = 0;
for j = op:numel(body)
    if body(j) == '(', depth = depth + 1;
    elseif body(j) == ')'
        depth = depth - 1;
        if depth == 0, cl = j; break; end
    end
end
inner = body(op+1:cl-1);
nums  = sscanf(strrep(strrep(inner, '(', ' '), ')', ' '), '%f');

if mod(numel(nums), nc) ~= 0
    error('foam:count', ...
        '%s: %d numbers is not a multiple of %d components', ...
        fname, numel(nums), nc);
end
v = reshape(nums, nc, []).';
end

% ----------------------------------------------------------------------
function x = local_scan(s)
s = strtrim(s);
x = sscanf(strrep(strrep(s, '(', ' '), ')', ' '), '%f').';
end

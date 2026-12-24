function v = read_patchfield(fname, patch)
%READ_PATCHFIELD  Read one boundary patch's values from an OpenFOAM field.
%
%   v = foam.read_patchfield(path, 'bottomWall')
%
%   foam.read_volfield returns the INTERNAL field. For a quantity that only
%   exists on the boundary - wallShearStress being the case that matters here -
%   the internal field is all zeros, and reading it silently returns zeros that
%   look like data. This reads the boundaryField entry instead.
%
%   Returns [] when the patch has no explicit value list (e.g. a calculated
%   patch written as "value uniform (0 0 0)" is returned as a single row).

if ~isfile(fname)
    error('foam:missingField', 'Field file not found: %s', fname);
end
txt = fileread(fname);

i0 = strfind(txt, 'boundaryField');
if isempty(i0)
    error('foam:noBoundaryField', 'No boundaryField block in %s', fname);
end
body = txt(i0(1):end);

% Locate the patch block and take text from it up to the next patch at the
% same nesting level. A simple brace walk is used because patch entries
% contain nested braces of their own.
p = regexp(body, ['(^|\n)\s*' regexptranslate('escape', patch) '\s*\r?\n?\s*\{'], 'once');
if isempty(p)
    error('foam:noPatch', 'Patch "%s" not found in %s', patch, fname);
end
op = p + find(body(p:end) == '{', 1) - 1;
depth = 0;
for j = op:numel(body)
    if body(j) == '{', depth = depth + 1;
    elseif body(j) == '}'
        depth = depth - 1;
        if depth == 0, cl = j; break; end
    end
end
blk = body(op:cl);

tok = regexp(blk, 'value\s+nonuniform\s+List<(\w+)>\s*(\d+)?\s*\(', 'tokens', 'once');
if isempty(tok)
    u = regexp(blk, 'value\s+uniform\s+([^;]+);', 'tokens', 'once');
    if isempty(u), v = []; return; end
    v = sscanf(strrep(strrep(u{1}, '(', ' '), ')', ' '), '%f').';
    return
end
switch tok{1}
    case 'scalar',     nc = 1;
    case 'vector',     nc = 3;
    case 'symmTensor', nc = 6;
    case 'tensor',     nc = 9;
    otherwise, error('foam:kind', 'Unsupported List<%s>', tok{1});
end
op2 = op + regexp(blk, 'value\s+nonuniform', 'once') - 1;
op2 = op2 + find(body(op2:cl) == '(', 1) - 1;
d = 0;
for j = op2:cl
    if body(j) == '(', d = d + 1;
    elseif body(j) == ')'
        d = d - 1;
        if d == 0, cl2 = j; break; end
    end
end
inner = body(op2+1:cl2-1);
nums  = sscanf(strrep(strrep(inner, '(', ' '), ')', ' '), '%f');
v = reshape(nums, nc, []).';
end

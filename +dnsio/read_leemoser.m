function D = read_leemoser(fname)
%READ_LEEMOSER  Read a Lee & Moser (2015) channel-flow statistics file.
%
%   Source: https://turbulence.oden.utexas.edu/ (accessed 2026-07-30)
%   Reference: Lee & Moser (2015) J. Fluid Mech. 774:395-415
%
%   Format: '%' comment header, then a numeric block. The LAST header line
%   before the rule of dashes names the columns, e.g.
%
%       % -----------End of header---------
%       %
%       %      y/delta        y^+         U       dU/dy       W        P
%       %------------------------------------------------------------------
%
%   Those names are parsed into D.columns so that downstream code selects a
%   column BY NAME. Nothing here should be indexed by a remembered position:
%   mean_prof is 6 columns (y/delta, y^+, U, dU/dy, W, P) but vel_fluc_prof
%   is 9 (y/delta, y^+, u'u', v'v', w'w', u'v', u'w', v'w', k), and the RSTE
%   budget files differ again.
%
%   D.raw       numeric block
%   D.columns   column names in file order (empty if the file has no name row)
%   D.header    the full comment header, verbatim

assert(exist(fname,'file')==2, 'dnsio:noFile', 'File not found: %s', fname);
fid = fopen(fname,'r'); c = onCleanup(@() fclose(fid));
hdr = {};
while true
    pos = ftell(fid); line = fgetl(fid);
    if ~ischar(line), break; end
    if startsWith(strtrim(line), '%')
        hdr{end+1} = line; %#ok<AGROW>
    else
        fseek(fid,pos,'bof'); break;
    end
end
A = cell2mat(textscan(fid, '', 'CollectOutput', true));

D = struct('file', fname, 'header', {hdr}, 'raw', A, 'columns', {local_columns(hdr)});

if ~isempty(D.columns) && numel(D.columns) ~= size(A,2)
    % Do not silently keep a mismatched mapping - that is how a column gets
    % read as the wrong quantity.
    error('dnsio:headerMismatch', ...
      ['%s: parsed %d column names but the data block has %d columns.\n' ...
       'Names: %s\nMap the columns explicitly rather than guessing.'], ...
       fname, numel(D.columns), size(A,2), strjoin(D.columns, ', '));
end
end

% =========================================================================
function names = local_columns(hdr)
%LOCAL_COLUMNS  The name row is the last header line that is neither blank
%   nor a rule of dashes. Returns {} when the file has no such row.
names = {};
for i = numel(hdr):-1:1
    s = strtrim(regexprep(hdr{i}, '^\s*%', ''));
    if isempty(s), continue; end
    if all(ismember(s, '- ')), continue; end          % rule of dashes
    if ~isempty(regexp(s, '^-+$', 'once')), continue; end
    tok = strsplit(strtrim(s));
    tok = tok(~cellfun(@isempty, tok));
    if numel(tok) >= 2
        names = tok;
    end
    return
end
end

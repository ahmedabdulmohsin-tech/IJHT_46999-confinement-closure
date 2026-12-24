function D = read_4tu_tecplot(fname)
%READ_4TU_TECPLOT  Read a Modesti/Pirozzoli square-duct DNS file (Tecplot ASCII).
%
%   Sources handled (same group, same writer):
%     - 4TU.ResearchData DOI 10.4121/19221657.v2 (thermal duct, Re_tau <= 2000)
%       Modesti & Pirozzoli (2022) J. Fluid Mech., arXiv:2203.07878.
%       LICENCE: CC BY 4.0, confirmed from the record metadata 2026-07-30.
%     - http://newton.dima.uniroma1.it/square_duct/stat/plotyz_Retau*.dat
%       Pirozzoli et al. (2018) J. Fluid Mech. 840:631-655.
%
%   FORMAT, as actually written by these files (verified, not assumed):
%
%       TITLE     = "Square Duct Retau=1000"
%       VARIABLES = "z"
%       "y"                          <- the VARIABLES list spans MANY lines
%       ...
%       ZONE T="Retau=1000"
%        STRANDID=0, SOLUTIONTIME=0
%        I=256, J=256, K=1, ZONETYPE=Ordered    <- grid dimensions
%        DATAPACKING=POINT
%        DT=(SINGLE SINGLE ... )                <- several zone-header lines
%        -9.99E-01 -9.99E-01 ...                <- then the numeric block
%
%   Two defects in the original implementation are fixed here, because both
%   failed silently rather than loudly:
%     1. the VARIABLES regex stopped at the first newline, so a 14-variable
%        file was read as having ONE column named "z";
%     2. the zone was located with regexp(...,'once'), which returns the START
%        index, so the body was sliced from inside the word "ZONE" and the
%        numeric parse began mid-header.
%
%   Row count is cross-checked against I*J from the zone header, so a
%   truncated download cannot pass as a complete field.
%
%   NOTE: the companion budgetsyz_ret*.dat files use a DIFFERENT, minimal
%   variant ("zone i= 512 , j= 512" and no VARIABLES line); their columns are
%   documented in readme_budgets.txt. They are not handled here - handle them
%   where they are used, with the readme's column list stated explicitly.

assert(exist(fname,'file')==2, 'dnsio:noFile', 'File not found: %s', fname);
txt = fileread(fname);

% The header is short; scan it line by line rather than with multiline
% regexes, so the parse is obvious and cannot silently slice mid-token.
head  = txt(1 : min(20000, numel(txt)));
lines = strsplit(head, newline);

iVarLine = find(~cellfun(@isempty, regexp(lines, 'VARIABLES\s*=', 'once')), 1);
assert(~isempty(iVarLine), 'dnsio:noVariables', ...
    'No VARIABLES line found in %s - this may not be a Tecplot ASCII file.', fname);
iZoneLine = find(~cellfun(@isempty, regexp(lines, '^\s*ZONE\>', 'once')), 1);
assert(~isempty(iZoneLine) && iZoneLine > iVarLine, 'dnsio:noZone', ...
    'No ZONE header found after VARIABLES in %s.', fname);

% ---- variable names: the quoted list spans VARIABLES= .. the ZONE line ---
names = regexp(strjoin(lines(iVarLine:iZoneLine-1), ' '), '"([^"]*)"', 'tokens');
names = cellfun(@(c) c{1}, names, 'UniformOutput', false);
assert(~isempty(names), 'dnsio:noVariables', ...
    'VARIABLES block in %s contains no quoted names.', fname);

% ---- zone header: grid size, and the first line of the numeric block -----
dims   = struct('I',NaN,'J',NaN,'K',NaN);
iDataLine = [];
for k = iZoneLine:numel(lines)
    line = lines{k};
    for f = {'I','J','K'}
        t = regexp(line, ['\<' f{1} '\s*=\s*(\d+)'], 'tokens', 'once');
        if ~isempty(t), dims.(f{1}) = str2double(t{1}); end
    end
    % data starts at the first all-numeric line of the declared width
    if isempty(regexp(line, '[A-DF-Za-df-z=("]', 'once')) ...
            && numel(sscanf(line, '%f')) == numel(names)
        iDataLine = k;  break
    end
end
assert(~isempty(iDataLine), 'dnsio:noData', ...
    ['Found no %d-column numeric line after the ZONE header in %s. ' ...
     'Inspect the file rather than loosening this check.'], numel(names), fname);

% absolute offset of that line in the full text
iData = sum(cellfun(@numel, lines(1:iDataLine-1))) + (iDataLine-1) + 1;

A = cell2mat(textscan(txt(iData:end), repmat('%f',1,numel(names)), ...
                      'CollectOutput', true));
assert(~isempty(A), 'dnsio:noData', 'No numeric rows parsed from %s.', fname);

% ---- integrity: the block must match the declared grid -------------------
if all(isfinite([dims.I dims.J]))
    nExpect = dims.I * dims.J;
    if isfinite(dims.K) && dims.K > 1, nExpect = nExpect * dims.K; end
    assert(size(A,1) == nExpect, 'dnsio:truncated', ...
      ['%s declares I=%d J=%d K=%d (%d points) but %d rows were read. ' ...
       'The file is truncated or the zone is not POINT-packed - re-download ' ...
       'rather than proceeding.'], fname, dims.I, dims.J, dims.K, nExpect, size(A,1));
end

D = struct('file', fname, 'columns', {names}, 'raw', A, 'dims', dims);
for i = 1:numel(names)
    D.(matlab.lang.makeValidName(names{i})) = A(:,i);
end
fprintf('read_4tu_tecplot: %s -> %d rows, %d variables (I=%d J=%d)\n', ...
        fname, size(A,1), numel(names), dims.I, dims.J);
end

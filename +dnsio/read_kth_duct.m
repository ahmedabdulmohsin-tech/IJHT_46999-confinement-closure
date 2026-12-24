function D = read_kth_duct(fname)
%READ_KTH_DUCT  Read a Vinuesa/KTH rectangular-duct DNS statistics file.
%
%   Source: https://www.mech.kth.se/~rvinuesa/DuctData/ (accessed 2026-07-30)
%   Reference: Vinuesa, Schlatter & Nagib (2018) Phys. Rev. Fluids 3:054606
%
%   Actual format of the published release (verified against the downloaded
%   files, not assumed): every file is a '%'-comment header followed by a
%   rectangular numeric block. There are NO column names in the files.
%
%     variable files (U,V,W,uu,vv,ww,uv,uw,vw):  Ny x Nz matrix over ONE
%       quadrant (symmetries already applied by KTH); y varies down the
%       rows, z across the columns
%     zcoord file, AR = 1:  three rows = [ut(z); z; y]   (y grid == z grid)
%     zcoord file, AR > 1:  two rows   = [ut(z); z]
%     ycoord file (AR > 1): one row    = y
%
%   z runs from -AR to 0 and y from -1 to 0 (outer units, duct half-height).
%   The header states the measured Retau and Reb (e.g. nominal 360 is
%   actually Retau = 341.98 for AR = 1); both are parsed into D so callers
%   use the measured value, not the nominal one.
%
%   This reader does not guess what a file contains - it returns the matrix
%   plus header and lets the caller map variables explicitly. It fails
%   loudly on ragged rows, because a silently mis-shaped matrix is the
%   single easiest way to produce a wrong paper.

assert(exist(fname,'file')==2, 'dnsio:noFile', 'File not found: %s', fname);
fid = fopen(fname,'r');  c = onCleanup(@() fclose(fid));

hdr = {};  rows = {};  nPerRow = [];
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    if isempty(strtrim(line)), continue; end
    if startsWith(strtrim(line), '%')
        hdr{end+1} = line; %#ok<AGROW>
    else
        [v, cnt] = sscanf(line, '%f');
        assert(cnt > 0, 'dnsio:badLine', ...
            'Non-numeric, non-comment line in %s: "%s"', fname, line);
        rows{end+1} = v.'; %#ok<AGROW>
        nPerRow(end+1) = cnt; %#ok<AGROW>
    end
end
assert(~isempty(rows), 'dnsio:noData', 'No data rows in %s', fname);
assert(all(nPerRow == nPerRow(1)), 'dnsio:raggedRows', ...
    ['Ragged data block in %s (row lengths %d..%d). The KTH block must be ' ...
     'rectangular; inspect the file rather than guessing.'], ...
    fname, min(nPerRow), max(nPerRow));

D = struct('file', fname, 'header', {hdr}, 'raw', vertcat(rows{:}));
D.Retau = local_hdr_num(hdr, 'Retau=([0-9.eE+-]+)');
D.Reb   = local_hdr_num(hdr, 'Reb=([0-9.eE+-]+)');
end

function v = local_hdr_num(hdr, pat)
% Last match wins: the first header line states the NOMINAL value
% ("... aspect ratio 1 and Retau=360"), the integral-quantities block
% further down states the MEASURED one ("% Retau=341.9805").
v = NaN;
for i = 1:numel(hdr)
    t = regexp(hdr{i}, pat, 'tokens', 'once');
    if ~isempty(t), v = str2double(t{1}); end
end
end

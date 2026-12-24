function test_dnsio_readers()
%TEST_DNSIO_READERS  The DNS readers must return the geometry they claim.
%
%   WHY THIS TEST EXISTS (WP0).
%   The KTH duct files carry a prose '%' header and a bare numeric matrix -
%   no column names. The original reader scraped words out of the prose and
%   treated them as column names, which turned a 150x150 quadrant matrix into
%   a "900x25" table of nonsense WITHOUT ERRORING. Every a priori b_ij would
%   have been computed from a reshaped array. read_kth_duct.m's own docstring
%   warns that a silently mis-shaped read is the easiest way to produce a
%   wrong paper; this test is the guard.
%
%   The check is a cross-check, not a stored magic number: each variable
%   matrix must be exactly (numel(y) x numel(z)) for the coordinate vectors
%   shipped alongside it in the same case.
%
%   SKIPS when data/ is absent, so a fresh clone still passes the suite.
%   BLOCKED-style skipping is correct here; silently "passing" without data
%   is not, hence the printed notice.

here = fileparts(mfilename('fullpath'));
root = fullfile(here, '..');
dataRoot = fullfile(root, 'data');

cfgs = {1, [180 360]; 3, [180 360]; 5, 180; 7, 180; 10, 180; 14, 180};
vars = {'U','V','W','uu','vv','ww','uv','uw','vw'};

nChecked = 0;
for i = 1:size(cfgs,1)
    ar = cfgs{i,1};
    for re = cfgs{i,2}
        d = fullfile(dataRoot, sprintf('AR%d', ar));
        zf = fullfile(d, sprintf('zcoord_%d_%d.prof.txt', ar, re));
        if exist(zf,'file') ~= 2, continue; end

        Z  = dnsio.read_kth_duct(zf);
        nz = size(Z.raw, 2);
        if ar == 1
            % square duct: zcoord holds [ut; z; y] and the y grid equals z
            assert(size(Z.raw,1) == 3, 'AR1 zcoord must hold 3 rows [ut;z;y], got %d', size(Z.raw,1));
            ny = nz;
        else
            assert(size(Z.raw,1) == 2, 'AR%d zcoord must hold 2 rows [ut;z], got %d', ar, size(Z.raw,1));
            Y  = dnsio.read_kth_duct(fullfile(d, sprintf('ycoord_%d_%d.prof.txt', ar, re)));
            assert(size(Y.raw,1) == 1, 'ycoord must hold a single row, got %d', size(Y.raw,1));
            ny = size(Y.raw, 2);
        end

        for v = 1:numel(vars)
            f = fullfile(d, sprintf('%s_%d_%d.prof.txt', vars{v}, ar, re));
            assert(exist(f,'file')==2, 'Missing %s while its case is present', f);
            D = dnsio.read_kth_duct(f);
            assert(isequal(size(D.raw), [ny nz]), ...
              ['%s read as %dx%d but its case grid is %dx%d. The reader is ' ...
               'reshaping the data - do NOT adjust the expected size, fix ' ...
               'the reader.'], f, size(D.raw,1), size(D.raw,2), ny, nz);
        end

        % The measured Retau in the header must be near the nominal one that
        % names the file. Catches a case directory populated from the wrong
        % Reynolds number.
        Du = dnsio.read_kth_duct(fullfile(d, sprintf('U_%d_%d.prof.txt', ar, re)));
        assert(isfinite(Du.Retau) && abs(Du.Retau - re)/re < 0.10, ...
          'AR%d nominal Retau=%d but header reports %.4f', ar, re, Du.Retau);

        % The duct must actually HAVE the aspect ratio its directory claims:
        % z spans [-AR, 0] and y spans [-1, 0] in half-height units. WP9 -
        % the confinement claim - stands or falls on these labels being right,
        % and AR14 is really 14.4, not 14.
        arTrue = ar;  if ar == 14, arTrue = 14.4; end
        z = Z.raw(2,:);
        assert(abs(min(z) + arTrue) < 1e-3 && abs(max(z)) < 1e-3, ...
          'AR%g case has z in [%.4f, %.4f]; expected [-%.4f, 0]', ...
          arTrue, min(z), max(z), arTrue);

        nChecked = nChecked + 1;
    end
end

% Lee & Moser: '%'-commented header then a numeric block. Column names come
% from the header, and read_leemoser errors if their count disagrees with the
% data width - so this checks the names are actually being found, not that a
% remembered column order happens to hold.
lmExpect = { ...
    'LM_Channel_0550_mean_prof.dat',     {'y/delta','y^+','U','dU/dy','W','P'}; ...
    'LM_Channel_0550_vel_fluc_prof.dat', {'y/delta','y^+','u''u''','v''v''','w''w''', ...
                                          'u''v''','u''w''','v''w''','k'} };
for i = 1:size(lmExpect,1)
    lm = fullfile(dataRoot, 'LM550', lmExpect{i,1});
    if exist(lm,'file') ~= 2, continue; end
    D = dnsio.read_leemoser(lm);
    assert(isequal(D.columns, lmExpect{i,2}), ...
      '%s columns parsed as {%s}, expected {%s}', lmExpect{i,1}, ...
      strjoin(D.columns,','), strjoin(lmExpect{i,2},','));
    assert(size(D.raw,1) > 100, '%s truncated: only %d rows', lmExpect{i,1}, size(D.raw,1));
    yd = D.raw(:,1);
    assert(all(diff(yd) > 0) && yd(1) >= 0, 'LM y/delta must increase from the wall');
    nChecked = nChecked + 1;
end

% The Reynolds-stress budget files must expose a pressure-strain column -
% WP2 scores the new closure against exactly that term.
rste = fullfile(dataRoot, 'LM550', 'LM_Channel_0550_RSTE_uv_prof.dat');
if exist(rste,'file') == 2
    D = dnsio.read_leemoser(rste);
    assert(any(strcmpi(D.columns, 'Pressure_Strain')), ...
      'RSTE budget file has no Pressure_Strain column; found {%s}', ...
      strjoin(D.columns, ','));
    nChecked = nChecked + 1;
end

% Tecplot ASCII (Modesti/Pirozzoli). The original reader stopped the
% VARIABLES list at the first newline (14 variables -> 1) and sliced the body
% from inside the word "ZONE". Both failed silently, so check the variable
% count and that the row count equals the I*J declared in the zone header.
tp = fullfile(dataRoot, 'SD_Re1000', 'plotyz_Retau1000.dat');
if exist(tp,'file') == 2
    D = evalc_quiet(@() dnsio.read_4tu_tecplot(tp));
    assert(numel(D.columns) > 1, ...
      ['Tecplot VARIABLES list read as %d name(s). The multi-line list is ' ...
       'being truncated - fix the reader.'], numel(D.columns));
    assert(size(D.raw,2) == numel(D.columns), ...
      'Tecplot data has %d columns but %d variable names', ...
      size(D.raw,2), numel(D.columns));
    assert(size(D.raw,1) == D.dims.I * D.dims.J, ...
      'Tecplot rows (%d) do not match declared I*J (%d)', ...
      size(D.raw,1), D.dims.I * D.dims.J);
    % one quadrant of the duct, in outer units
    assert(all(D.raw(:,1) >= -1.001 & D.raw(:,1) <= 0.001), 'z outside [-1,0]');
    assert(all(D.raw(:,2) >= -1.001 & D.raw(:,2) <= 0.001), 'y outside [-1,0]');
    nChecked = nChecked + 1;
end

% The thermal duct archive is what G9/WP10 is scored against. Check that the
% heat-flux variables are actually present - a momentum-only file read under
% this name would make every Nu and Prt number meaningless.
th = fullfile(dataRoot, 'SDT_Re2000', 'DUCT_DATA', 'plotyz_A.dat');
if exist(th,'file') == 2
    D = evalc_quiet(@() dnsio.read_4tu_tecplot(th));
    needed = {'\theta/\theta_bulk','(\theta u)^*','(\theta v)^*','(\theta w)^*'};
    for n = 1:numel(needed)
        assert(any(strcmp(D.columns, needed{n})), ...
          'Thermal duct file lacks %s; found {%s}', needed{n}, strjoin(D.columns,','));
    end
    assert(size(D.raw,1) == D.dims.I * D.dims.J, 'thermal duct row count mismatch');
    nChecked = nChecked + 1;
end

if nChecked == 0
    fprintf(['    (skipped: no DNS data on disk - run data/download_datasets.sh; ' ...
             'this test only guards readers against data that exists)\n']);
end
end

function out = evalc_quiet(f)
txt = evalc('out = f();'); %#ok<NASGU>
end

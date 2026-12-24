function D = load_case(caseID, dataRoot, varargin)
%LOAD_CASE  Assemble one reference DNS case into a single standard struct.
%
%   D = dnsio.load_case('LM550')          % plane channel
%   D = dnsio.load_case('SD_Re1000')      % square duct, cross-plane
%   D = dnsio.load_case('AR7')            % rectangular duct, cross-plane
%   D = dnsio.load_case('AR1','data','Retau',180)   % pick the nominal Re_tau
%
%   'Retau' (rectangular ducts only) selects which nominal Reynolds number to
%   read. It defaults to 180 ON PURPOSE: KTH publishes AR >= 5 at 180 only, so
%   180 is the only value at which an aspect-ratio sweep is a MATCHED
%   comparison. Defaulting to the highest available per case would silently
%   confound Reynolds number with aspect ratio, which is precisely what the
%   confinement claim must not do.
%
%   WHY THIS EXISTS
%   Each group ships a different layout (Lee & Moser: several 1-D column
%   files; Sapienza/4TU: one Tecplot cross-plane file; KTH: one matrix file
%   per variable). Everything downstream wants the same thing. The mapping is
%   written out explicitly, per dataset, ONCE - here - because a silently
%   mis-mapped column is the easiest way to produce a wrong paper.
%
%   OUTPUT (common to every geometry)
%     D.caseID, D.geometry, D.Retau
%     D.R      [N x 6]  Reynolds stresses, Voigt [11 22 33 12 13 23],
%                       normalised by u_tau^2
%     D.k      [N x 1]  = 0.5 R_ii
%     D.b      [N x 6]  anisotropy tensor
%   Plane channel additionally:
%     D.y, D.yplus, D.Uplus, D.dUdy_plus, D.eps_plus (when the budget file is
%     present), D.pressureStrain [N x 4] for (uu,vv,ww,uv) when available
%   Duct geometries additionally:
%     D.z, D.y  [N x 1] cross-plane coordinates (outer units, one quadrant)
%     D.U, D.V, D.W     mean velocities; V,W are the secondary motion
%     D.ny, D.nz        grid dimensions, so a field can be reshaped
%     D.AR              aspect ratio
%
%   Stresses are returned in WALL units (u_tau^2). b_ij is dimensionless and
%   therefore unaffected by that choice.

if nargin < 2 || isempty(dataRoot), dataRoot = 'data'; end
pr = inputParser;
addParameter(pr, 'Retau', 180, @(x) isnumeric(x) && isscalar(x));
parse(pr, varargin{:});
opt = pr.Results;

reg = evalc_quiet(@() dnsio.build_case_registry(dataRoot));
row = find(strcmp(local_col(reg,'CaseID'), caseID), 1);
assert(~isempty(row), 'dnsio:unknownCase', ...
    'Case "%s" is not in the registry.', caseID);
geom = local_cell(local_col(reg,'Geometry'), row);

switch geom
    case {'channel','channelTherm'}
        D = local_channel(caseID, dataRoot);
    case {'squareDuct','squareDuctTh'}
        D = local_tecplot_duct(caseID, dataRoot);
    case 'rectDuct'
        D = local_kth_duct(caseID, dataRoot, opt.Retau);
    otherwise
        error('dnsio:unsupportedGeometry', ...
            'load_case has no mapping for geometry "%s" (case %s).', geom, caseID);
end

D.caseID   = caseID;
D.geometry = geom;
D.k = 0.5*sum(D.R(:,1:3), 2);
D.b = model.anisotropy(D.R, D.k);

% b_ij is UNDEFINED where there is no turbulence: at a no-slip wall every
% stress is exactly zero, so b degenerates to -1/3 on the diagonal and its
% trace reads -1 instead of 0. Those points are not data and must not be
% plotted or correlated. D.valid marks the points where b is meaningful.
kRef    = max(D.k);
D.valid = D.k > 1e-6 * max(kRef, eps);
assert(max(abs(sum(D.b(D.valid,1:3), 2))) < 1e-9, 'dnsio:notTraceless', ...
    'b_ij is not traceless on the valid points of %s - the stress mapping is wrong.', caseID);
end

% =========================================================================
function D = local_channel(caseID, dataRoot)
%LOCAL_CHANNEL  Lee & Moser (2015).
%   Column names are READ FROM THE FILE HEADER by dnsio.read_leemoser and
%   matched by name here - never by position, because the width differs
%   between the mean, fluctuation and budget files.
d  = fullfile(dataRoot, caseID);
re = regexp(caseID, '\d+', 'match', 'once');
tag = sprintf('%04d', str2double(re));

fMean = fullfile(d, sprintf('LM_Channel_%s_mean_prof.dat', tag));
fFluc = fullfile(d, sprintf('LM_Channel_%s_vel_fluc_prof.dat', tag));
assert(exist(fMean,'file')==2 && exist(fFluc,'file')==2, 'dnsio:noFile', ...
    'Channel case %s needs both mean_prof and vel_fluc_prof in %s.', caseID, d);

M = dnsio.read_leemoser(fMean);
F = dnsio.read_leemoser(fFluc);

D.y         = local_pick(M, 'y/delta');
D.yplus     = local_pick(M, 'y^+');
D.Uplus     = local_pick(M, 'U');
D.dUdy_plus = local_pick(M, 'dU/dy');
D.Retau     = str2double(re);

% Voigt [11 22 33 12 13 23] <- u'u' v'v' w'w' u'v' u'w' v'w'.
% The header spells the components with apostrophes; build the names rather
% than writing escaped literals, which is where this is easy to get wrong.
q  = char(39);
cn = @(a,b) [a q b q];
D.R = [ local_pick(F, cn('u','u')), local_pick(F, cn('v','v')), local_pick(F, cn('w','w')), ...
        local_pick(F, cn('u','v')), local_pick(F, cn('u','w')), local_pick(F, cn('v','w')) ];

% dissipation and the pressure-strain budget, when the RSTE files are present
fk = fullfile(d, sprintf('LM_Channel_%s_RSTE_k_prof.dat', tag));
if exist(fk,'file') == 2
    K = dnsio.read_leemoser(fk);
    % The header defines the budget as
    %   Balance = Production + Turb_Trans + Visc_Trans + Press_Strain
    %             + Press_Trans - Vis_Diss
    % i.e. Viscous_Dissipation is stored as a POSITIVE magnitude and
    % subtracted. So eps+ is the column as-is; do not negate it.
    D.eps_plus = local_pick(K, 'Viscous_Dissipation');
end
comps = {'uu','vv','ww','uv'};
PS = [];
for i = 1:numel(comps)
    fb = fullfile(d, sprintf('LM_Channel_%s_RSTE_%s_prof.dat', tag, comps{i}));
    if exist(fb,'file') ~= 2, PS = []; break; end
    B = dnsio.read_leemoser(fb);
    PS(:,i) = local_pick(B, 'Pressure_Strain'); %#ok<AGROW>
end
if ~isempty(PS), D.pressureStrain = PS; D.psComponents = comps; end
end

% =========================================================================
function D = local_tecplot_duct(caseID, dataRoot)
%LOCAL_TECPLOT_DUCT  Pirozzoli/Modesti cross-plane Tecplot statistics.
d = fullfile(dataRoot, caseID);
f = local_first_existing({ ...
      fullfile(d, 'plotyz_Retau1000.dat'), ...
      fullfile(d, 'DUCT_DATA', 'plotyz_F.dat')});
T = dnsio.read_4tu_tecplot(f);

D.z = local_pick(T, {'z','z/h'});
D.y = local_pick(T, {'y','y/h'});
D.U = local_pick(T, {'u/ub','u/ubulk'});
D.V = local_pick(T, {'v/ub','v/ubulk'});
D.W = local_pick(T, {'w/ub','w/ubulk'});
D.R = [ local_pick(T, {'u2/utau*^2','u2^*'}), ...
        local_pick(T, {'v2/utau*^2','v2^*'}), ...
        local_pick(T, {'w2/utau*^2','w2^*'}), ...
        local_pick(T, {'uv/utau*^2','uv^*'}), ...
        local_pick(T, {'uw/utau*^2','uw^*'}), ...
        local_pick(T, {'vw/utau*^2','vw^*'}) ];
D.nz = T.dims.I;  D.ny = T.dims.J;  D.AR = 1;
t = regexp(T.file, 'Retau=?(\d+)', 'tokens', 'once');
D.Retau = local_title_retau(f);
if isempty(D.Retau) && ~isempty(t), D.Retau = str2double(t{1}); end
end

% =========================================================================
function D = local_kth_duct(caseID, dataRoot, reWanted)
%LOCAL_KTH_DUCT  Vinuesa et al. rectangular ducts.
%   Each variable is an (Ny x Nz) matrix over ONE quadrant. zcoord holds
%   [ut; z] (+ a y row when AR = 1); ycoord holds y for AR > 1.
%   Velocities and stresses are normalised by the BULK velocity, not u_tau
%   (the file headers define Re_b on U_b and the duct half-height). b_ij is a
%   ratio and is unaffected.
d  = fullfile(dataRoot, caseID);
ar = str2double(regexp(caseID, '\d+', 'match', 'once'));

re = reWanted;
if exist(fullfile(d, sprintf('zcoord_%d_%d.prof.txt', ar, re)),'file') ~= 2
    avail = [];
    for cand = [180 360]
        if exist(fullfile(d, sprintf('zcoord_%d_%d.prof.txt', ar, cand)),'file')==2
            avail(end+1) = cand; %#ok<AGROW>
        end
    end
    error('dnsio:noSuchRetau', ...
      ['%s has no nominal Retau=%g data (available: %s). KTH publishes ' ...
       'AR >= 5 at 180 only - do not substitute a different Reynolds number ' ...
       'silently.'], caseID, re, mat2str(avail));
end

Z = dnsio.read_kth_duct(fullfile(d, sprintf('zcoord_%d_%d.prof.txt', ar, re)));
zv = Z.raw(2,:).';                          % [Nz x 1]
if ar == 1
    yv = Z.raw(3,:).';
else
    Y  = dnsio.read_kth_duct(fullfile(d, sprintf('ycoord_%d_%d.prof.txt', ar, re)));
    yv = Y.raw(1,:).';                      % [Ny x 1]
end
Nz = numel(zv);  Ny = numel(yv);

get = @(v) local_kth_var(d, v, ar, re, Ny, Nz);
U = get('U');  V = get('V');  W = get('W');

[ZZ, YY] = meshgrid(zv, yv);                % both [Ny x Nz]
D.z  = ZZ(:);   D.y  = YY(:);
D.U  = U(:);    D.V  = V(:);    D.W  = W(:);
D.ny = Ny;      D.nz = Nz;
D.AR = ar;  if ar == 14, D.AR = 14.4; end
D.Retau  = Z.Retau;                          % MEASURED, from the header
D.ReTauNominal = re;
D.utau_z = Z.raw(1,:).';

% KTH ships uu, vv, ww, uv, uw, vw with x = streamwise, y = wall-normal,
% z = spanwise - the same index order used throughout this repository.
D.R = [ reshape(get('uu'),[],1), reshape(get('vv'),[],1), reshape(get('ww'),[],1), ...
        reshape(get('uv'),[],1), reshape(get('uw'),[],1), reshape(get('vw'),[],1) ];
end

function M = local_kth_var(d, v, ar, re, Ny, Nz)
f = fullfile(d, sprintf('%s_%d_%d.prof.txt', v, ar, re));
assert(exist(f,'file')==2, 'dnsio:noFile', 'Missing %s', f);
Dv = dnsio.read_kth_duct(f);
assert(isequal(size(Dv.raw), [Ny Nz]), 'dnsio:shapeMismatch', ...
  ['%s is %dx%d but the case grid is %dx%d. Fix the reader; do not reshape ' ...
   'to make it fit.'], f, size(Dv.raw,1), size(Dv.raw,2), Ny, Nz);
M = Dv.raw;
end

% =========================================================================
function v = local_pick(D, name)
%LOCAL_PICK  Fetch a column BY NAME, accepting a list of accepted spellings.
if ischar(name), name = {name}; end
for i = 1:numel(name)
    j = find(strcmp(D.columns, name{i}), 1);
    if ~isempty(j), v = D.raw(:,j); return; end
end
error('dnsio:noSuchColumn', ...
  'None of {%s} found in %s.\nAvailable: %s', ...
  strjoin(name, ', '), D.file, strjoin(D.columns, ', '));
end

function f = local_first_existing(cands)
for i = 1:numel(cands)
    if exist(cands{i},'file')==2, f = cands{i}; return; end
end
error('dnsio:noFile', 'None of these exist:\n  %s', strjoin(cands, sprintf('\n  ')));
end

function re = local_title_retau(f)
fid = fopen(f,'r'); c = onCleanup(@() fclose(fid));
t = regexp(fgetl(fid), 'Retau\s*=\s*(\d+)', 'tokens', 'once');
re = [];  if ~isempty(t), re = str2double(t{1}); end
end

function out = evalc_quiet(f)
txt = evalc('out = f();'); %#ok<NASGU>
end

function c = local_col(T, name)
if isstruct(T) && isfield(T,'isCompatTable'), c = T.(name); else, c = T.(name); end
end
function v = local_cell(c, i)
v = c{i};  if iscell(v), v = v{1}; end
end

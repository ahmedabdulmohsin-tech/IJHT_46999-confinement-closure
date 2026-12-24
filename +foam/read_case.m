function s = read_case(caseDir, timeName)
%READ_CASE  Read the converged cross-plane solution of a squareDuct run.
%
%   s = foam.read_case(caseDir)            latest time
%   s = foam.read_case(caseDir, '20000')   a specific time
%
%   Returns a struct with
%     .y .z   [N x 1]  cell centres (from the writeCellCentres output)
%     .U      [N x 3]  mean velocity
%     .R      [N x 6]  Reynolds stresses in VOIGT order (11 22 33 12 13 23)
%     .k .eps [N x 1]
%     .Us     [N x 1]  in-plane (secondary) velocity magnitude
%     .alphaEB, .Lambda  [N x 1] when the run used confinementRSM
%     .time   char
%
%   The duct mesh is one cell thick in x, so the internal field is the whole
%   cross-plane solution and no interpolation is involved.

if nargin < 2 || isempty(timeName)
    d = dir(caseDir);
    tn = {d([d.isdir]).name};
    tv = str2double(tn);
    ok = ~isnan(tv) & tv > 0;
    if ~any(ok)
        error('foam:noTimes', 'No written time directories in %s', caseDir);
    end
    [~, im] = max(tv(ok));
    okn = tn(ok);
    timeName = okn{im};
end
td = fullfile(caseDir, timeName);
s.time = timeName;

% ---- cell centres ----------------------------------------------------
% The mesh is static, so C is the same in every time directory. Fall back to
% any other time that has it: writeCellCentres may have been configured
% onEnd, which leaves the intermediate checkpoints without one, and those
% checkpoints are exactly what figs.check_stationary needs to read.
Cf = fullfile(td, 'C');
if ~isfile(Cf)
    alt = dir(fullfile(caseDir, '*', 'C'));
    if isempty(alt)
        error('foam:noC', ...
            ['No cell-centre field C anywhere in %s. Run\n' ...
             '    postProcess -func writeCellCentres -time 0\n' ...
             'in the case directory, or set the writeCellCentres function ' ...
             'object to writeControl writeTime.'], caseDir);
    end
    Cf = fullfile(alt(1).folder, alt(1).name);
end
C = foam.read_volfield(Cf);
s.y = C(:,2);  s.z = C(:,3);
N = size(C,1);

% ---- velocity --------------------------------------------------------
s.U  = local_expand(foam.read_volfield(fullfile(td,'U')), N);
s.Us = hypot(s.U(:,2), s.U(:,3));

% ---- Reynolds stresses: OpenFOAM (xx xy xz yy yz zz) -> Voigt --------
% A linear eddy-viscosity model (k-omega SST, k-epsilon, Spalart-Allmaras)
% does not carry R as a solution variable and writes none. Rather than skip
% those cases, reconstruct R from the model's OWN constitutive relation,
%     R_ij = (2/3) k delta_ij - 2 nu_t S_ij,
% and record that it was reconstructed. This is not a convenience: it is what
% the model actually predicts, and it makes the structural limitation explicit
% - in fully developed duct flow dU/dx = 0, so R_11 comes out at exactly 2k/3
% with no streamwise elevation, and R_23 = -nu_t (dV/dz + dW/dy) vanishes with
% the secondary motion, which is why such models predict no secondary flow at
% all.
s.RfromBoussinesq = false;
Rp = fullfile(td, 'R');
if isfile(Rp)
    Rf = local_expand(foam.read_volfield(Rp), N);
    s.R = Rf(:, [1 4 6 2 3 5]);
    s.k = 0.5*sum(s.R(:,1:3), 2);
else
    kp = fullfile(td,'k');  np = fullfile(td,'nut');
    if ~isfile(kp) || ~isfile(np)
        error('foam:noStresses', ...
            ['%s has neither R nor the (k, nut) pair needed to reconstruct ' ...
             'it. Cannot report Reynolds stresses for this case.'], td);
    end
    s.k   = local_expand(foam.read_volfield(kp), N);
    nut   = local_expand(foam.read_volfield(np), N);
    s.R   = local_boussinesq(s.y, s.z, s.U, s.k, nut);
    s.RfromBoussinesq = true;
end

ep = fullfile(td,'epsilon');
if isfile(ep)
    s.eps = local_expand(foam.read_volfield(ep), N);
elseif isfile(fullfile(td,'omega'))
    % epsilon = Cmu k omega, the standard conversion.
    om = local_expand(foam.read_volfield(fullfile(td,'omega')), N);
    s.eps = 0.09 * s.k .* om;
    s.epsFromOmega = true;
end

% ---- optional confinementRSM diagnostics -----------------------------
% 'f' is EB-RSM's elliptic blending function, the direct analogue of alphaEB.
% Reading it lets the two be compared at the same wall distance.
% 'T' and 'alphat' are present only for cases run with confinementThermalFoam;
% every consumer must therefore test isfield() before using them rather than
% assuming a thermal case.
for f = {'alphaEB','Lambda','alphaEB0','alphaEB1','nut','f','k','T','alphat'}
    p = fullfile(td, f{1});
    if isfile(p), s.(f{1}) = local_expand(foam.read_volfield(p), N); end
end
end

% ----------------------------------------------------------------------
function R = local_boussinesq(y, z, U, k, nut)
%LOCAL_BOUSSINESQ  R_ij = (2/3) k d_ij - 2 nu_t S_ij on the cross-plane grid.
%   The duct is streamwise homogeneous, so d/dx = 0 and only y,z derivatives
%   are needed. Voigt order (11 22 33 12 13 23).
[yu,~,iy] = uniquetol(y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
assert(ny*nz == numel(y), 'foam:notStructured', ...
    'Boussinesq reconstruction needs a structured grid; %d cells vs %d x %d.', ...
    numel(y), ny, nz);
lin = sub2ind([ny nz], iy, iz);
g = @(v) local_grid(v, lin, ny, nz);
[Ux, Uy, Uz] = deal(g(U(:,1)), g(U(:,2)), g(U(:,3)));

[dUxdz, dUxdy] = gradient(Ux, zu(:).', yu(:));
[~,     dUydy] = gradient(Uy, zu(:).', yu(:));
[dUydz, ~    ] = gradient(Uy, zu(:).', yu(:));
[dUzdz, ~    ] = gradient(Uz, zu(:).', yu(:));
[~,     dUzdy] = gradient(Uz, zu(:).', yu(:));

S11 = zeros(ny,nz);                      % d/dx = 0 in a developed duct
S22 = dUydy;
S33 = dUzdz;
S12 = 0.5*dUxdy;
S13 = 0.5*dUxdz;
S23 = 0.5*(dUydz + dUzdy);

tk = 2/3*k;
R = [ tk - 2*nut.*S11(lin), ...
      tk - 2*nut.*S22(lin), ...
      tk - 2*nut.*S33(lin), ...
         - 2*nut.*S12(lin), ...
         - 2*nut.*S13(lin), ...
         - 2*nut.*S23(lin) ];
end

function G = local_grid(v, lin, ny, nz)
G = zeros(ny,nz);  G(lin) = v;
end

function v = local_expand(v, N)
%LOCAL_EXPAND  A uniform field comes back as one row; broadcast it.
%
%   The length check is not pedantry. A checkpoint written while a solver was
%   killed can be truncated: an SSG run left an R file holding 71907 numbers
%   instead of 86400. That one was caught because 71907 is not divisible by 6,
%   but a truncation landing on a multiple of the component count would have
%   read as a perfectly valid, silently WRONG field. Anything that is neither
%   uniform nor full-length is a bad write, and saying so here costs nothing.
if size(v,1) == 1 && N > 1
    v = repmat(v, N, 1);
end
assert(size(v,1) == N, 'foam:shortField', ...
    ['field has %d cell values but the mesh has %d. The checkpoint is ' ...
     'truncated - most likely written while the solver was killed. Delete ' ...
     'that time directory and restart from the previous one.'], size(v,1), N);
end

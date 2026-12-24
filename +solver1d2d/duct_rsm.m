function out = duct_rsm(cfg)
%DUCT_RSM  Fully developed rectangular-duct Reynolds-stress solver (2-D).
%
%   out = solver1d2d.duct_rsm(solver1d2d.duct_config('AR',1,'Retau',1000))
%
%   PURPOSE (WP4/WP8/WP9)
%   The plane channel cannot test this closure's central claim: it has one
%   wall, so Lambda never sees a corner and the secondary flow that the
%   blocking term is supposed to influence does not exist. This solver is the
%   smallest geometry in which the confinement hypothesis is falsifiable.
%
%   GEOMETRY AND NON-DIMENSIONALISATION
%     One quadrant: y in [0,1], z in [0,AR]. Walls at y=0, z=0; symmetry at
%     y=1, z=AR. u_tau = 1, h = 1, nu = 1/Retau.
%     x streamwise, y wall-normal (height), z spanwise (width).
%     Voigt order [11 22 33 12 13 23] = [uu vv ww uv uw vw].
%
%   EQUATIONS
%     streamwise momentum   V U_y + W U_z = Pi + nu lap(U) - (uv)_y - (uw)_z
%     streamwise vorticity  V w_y + W w_z = nu lap(w) + S_w
%       S_w = (d2/dz2 - d2/dy2)(vw) + d2/dydz(vv - ww)
%       This is the ONLY thing that drives secondary flow. It is identically
%       zero for an isotropic-eddy-viscosity closure, which is why k-epsilon
%       predicts none; it is non-zero here because the closure is anisotropic.
%     streamfunction        lap(psi) = -w,  V = psi_z,  W = -psi_y
%     6 Reynolds stresses   V R_y + W R_z = P + phi - eps_ij + diffusion
%     dissipation           standard, with the elliptic-blended time scale
%     elliptic blending     alpha - L^2 lap(alpha) = 1
%
%   MODELLING
%     phi_ij = phi_ij^h (LRR or SSG) + phi_ij,B (blocking, this work)
%     The blocking directions come from grad(alpha), NOT from a precomputed
%     geometric wall normal, so the closure stays wall-normal-free and both
%     walls contribute near a corner. That is what makes Lambda meaningful
%     here (see CLAUDE.md RULE 1).
%
%   METHOD
%     Segregated, under-relaxed. Each transported quantity is assembled as a
%     sparse system and solved directly - line relaxation was not robust
%     enough for the stress/secondary-flow coupling. Realizability is
%     projected periodically.

C  = cfg.constants;
Re = cfg.Retau;  nu = 1/Re;  AR = cfg.AR;
ny = cfg.ny;     nz = cfg.nz;

% ---- grid: tanh clustering toward BOTH walls ---------------------------
y = local_stretch(ny, 1,  cfg.stretch);      % wall at y=0, symmetry at y=1
z = local_stretch(nz, AR, cfg.stretch);      % wall at z=0, symmetry at z=AR
[ZZ, YY] = meshgrid(z, y);                   % [ny x nz]
N  = ny*nz;
g  = local_geometry(y, z);                   % difference weights, once

isWall = false(ny,nz);  isWall(1,:) = true;  isWall(:,1) = true;
wallIdx = find(isWall);

% Per-wall-direction Dirichlet sets for the two blocking measures.
% y-walls: the bottom row (y = 0).   z-walls: the first column (z = 0).
isWallY = false(ny,nz);  isWallY(1,:) = true;   wallIdxY = find(isWallY);
isWallZ = false(ny,nz);  isWallZ(:,1) = true;   wallIdxZ = find(isWallZ);

% ---- initial guess ------------------------------------------------------
dw   = min(YY, ZZ);                          % distance to the nearer wall
dwp  = dw*Re;
U    = (1/0.41)*log(1+0.41*dwp) + 7.8*(1-exp(-dwp/11) - (dwp/11).*exp(-0.33*dwp));
U(isWall) = 0;
k    = max(0.5*(1 - dw).*(1-exp(-dwp/25)).^2*4.0, 1e-8);
eps  = max(k.^1.5 ./ max(0.41*dw + 1e-4, 1e-4), 1e-8);
R    = [1.1*k(:), 0.4*k(:), 0.5*k(:), zeros(N,1), zeros(N,1), zeros(N,1)];
psi  = zeros(N,1);  omx = zeros(N,1);
V    = zeros(N,1);  W   = zeros(N,1);
U    = U(:);  k = k(:);  eps = eps(:);

% ---- optional warm start ------------------------------------------------
if ~isempty(cfg.warmStart)
    ws = cfg.warmStart;
    assert(numel(ws.U) == N && ws.ny == ny && ws.nz == nz, ...
      'solver1d2d:warmStartMismatch', ...
      ['warmStart is on a %dx%d grid but this case is %dx%d. Interpolating ' ...
       'between grids is not implemented - rerun the donor on this grid.'], ...
       ws.ny, ws.nz, ny, nz);
    U = ws.U;  V = ws.V;  W = ws.W;  R = ws.R;  eps = ws.eps;
    psi = ws.psi;  omx = ws.omx;  k = ws.k;
end

hist = struct('iter',[],'res',[]);
res  = inf;  it = 0;  w = cfg.relax;

while it < cfg.maxIter && res > cfg.tol
    it = it + 1;
    Rold = R;  epsOld = eps;

    k = max(0.5*sum(R(:,1:3),2), 1e-10);
    T = max(k./max(eps,1e-12), C.eps.Ct*sqrt(nu./max(eps,1e-12)));
    L = C.eps.CL * max( k.^1.5./max(eps,1e-12), ...
                        C.eps.Ceta*(nu^3./max(eps,1e-12)).^0.25 );

    % ---- elliptic blending ----------------------------------------------
    % THREE alpha fields, and the reason matters.
    %
    % alph  : alpha = 0 on EVERY wall. This is the standard EB-RSM blending
    %         scalar and is what the dissipation tensor below uses.
    %
    % alphY : alpha = 0 on the y-walls only (zero-gradient on the z-walls)
    % alphZ : alpha = 0 on the z-walls only
    %         These give ONE BLOCKING MEASURE PER WALL DIRECTION, which is
    %         what Lambda's power mean is defined over.
    %
    % Solving a single alpha and feeding it to lambda_confinement collapses
    % the sum to one term, so Lambda = lam and the composition is INERT - the
    % corner never sees 2^(1/p) and the confinement mechanism is switched off
    % in everything but name. That is the defect documented in
    % openfoam/src/confinementRSM/README.md, and it was present here too.
    alph  = local_solve_alpha(g, L, wallIdx,  N);
    alphY = local_solve_alpha(g, L, wallIdxY, N);
    alphZ = local_solve_alpha(g, L, wallIdxZ, N);
    a3    = alph.^3;

    % ---- per-wall blocking measures and directions ----------------------
    % Directions come from grad(alpha_w), so the closure stays wall-normal-free
    % (CLAUDE.md RULE 1): no precomputed geometric normal is used, which is
    % what lets both walls contribute independently near a corner.
    nW = zeros(N,3,2);
    [ay, az] = local_grad(g, alphY);
    gm = sqrt(ay.^2 + az.^2) + 1e-30;
    nW(:,2,1) = ay./gm;  nW(:,3,1) = az./gm;
    [by, bz] = local_grad(g, alphZ);
    gm = sqrt(by.^2 + bz.^2) + 1e-30;
    nW(:,2,2) = by./gm;  nW(:,3,2) = bz./gm;

    % ---- velocity gradients --------------------------------------------
    [Uy, Uz] = local_grad(g, U);
    [Vy, Vz] = local_grad(g, V);
    [Wy, Wz] = local_grad(g, W);
    G = zeros(3,3,N);
    G(1,2,:) = Uy;  G(1,3,:) = Uz;
    G(2,2,:) = Vy;  G(2,3,:) = Vz;
    G(3,2,:) = Wy;  G(3,3,:) = Wz;
    [S, Om] = util.gradients_from_U(G);

    % ---- closure --------------------------------------------------------
    [P, Pk] = model.production(R, S, Om);
    switch upper(cfg.model)
        case 'LRR', phiH = model.phi_LRR(R, eps, k, S, Om, C);
        case 'SSG', phiH = model.phi_SSG(R, eps, k, S, Om, C);
    end
    if cfg.blocking
        % [N x 2]: one measure per wall direction. Lambda composes them, so at
        % a corner where both -> 1 it reaches 2^(1/p) = 2.242 for the
        % RDT-derived p, which is the whole point.
        lam    = [model.blocking_measure(alphY, C), ...
                  model.blocking_measure(alphZ, C)];
        Lambda = model.lambda_confinement(lam, C);

        % NORMALISED per-wall weights, w_w = lam_w^p / sum_v lam_v^p.
        % phi_blocking already multiplies by CB*Lambda, so the weights must
        % sum to ONE - the total weight is then exactly Lambda. Passing the
        % raw lam_w instead (as this did before) multiplies by Lambda AND
        % lam, i.e. lam^2 at a single wall, which drove the term to
        % (1-alpha)^6 and made it inert. With normalised weights the single-
        % wall limit is CB*(1-alpha^3)*(eps/k), exactly EB-RSM.
        pw = C.blocking.p;
        wnum = lam.^pw;
        wgt  = wnum ./ max(sum(wnum,2), 1e-30);

        phiB = model.phi_blocking(R, eps, k, nW, wgt, Lambda, C);
    else
        phiB = zeros(N,6);  Lambda = zeros(N,1);  lam = zeros(N,2);
        wgt  = zeros(N,2);
    end

    % Elliptic blending of the homogeneous part, as EB-RSM does:
    %   Phi = Lambda*Phi^W + alpha^3*Phi^H
    % Adding phi^h at full strength on top of phi_B double-counts the near-wall
    % region and lets the Rotta return-to-isotropy erase the anisotropy that
    % the blocking term is there to create.
    phi = a3.*phiH + phiB;

    epsIJ = zeros(N,6);
    for m = 1:6
        dv = double(m <= 3);
        epsIJ(:,m) = (1-a3).*eps.*R(:,m)./max(k,1e-12) + a3.*eps.*(2/3).*dv;
    end

    nut = C.eps.Cmu * max(R(:,2),1e-12) .* T;    % Daly-Harlow, wall-normal

    % ---- stresses -------------------------------------------------------
    switch upper(cfg.model)
        case 'LRR', Cslow = C.LRR.C1*ones(N,1);
        case 'SSG', Cslow = C.SSG.C1/2 + C.SSG.C1s*max(Pk,0)./max(eps,1e-12)/2;
    end
    % phi^h is now weighted by alpha^3, so the part of it that is linear in R
    % must be damped identically or the implicit split no longer linearises
    % the source it stands for.
    SpSlow = a3 .* Cslow .* eps ./ max(k,1e-12);
    SpDiss = (1-a3) .* eps ./ max(k,1e-12);
    SpBlk  = zeros(N,1);
    if cfg.blocking
        % The weights sum to one, so the total linear coefficient from
        % phi_blocking is CB*Lambda, not CB*Lambda*sum(lam).
        SpBlk = C.blocking.CB .* Lambda .* eps ./ max(k,1e-12);
    end
    Sp = SpSlow + SpDiss + SpBlk;

    % All six stress equations share the SAME operator - identical V, W,
    % diffusivity and implicit sink Sp - and differ only in their source. So
    % assemble and factorise once and solve six right-hand sides. Same answer,
    % roughly six times less linear-algebra work, which is what makes the
    % aspect-ratio sweep affordable.
    SeAll = P + phi - epsIJ + Sp.*R;
    Rnew  = local_transport_multi(g, V, W, nu + nut, SeAll, Sp, wallIdx, N);
    R     = (1-w)*R + w*Rnew;
    R(:,1:3) = max(R(:,1:3), 1e-12);
    if mod(it, cfg.realizEvery) == 0
        R = model.realizability_project(R, C.num.tiny);
    end

    % ---- dissipation ----------------------------------------------------
    k    = max(0.5*sum(R(:,1:3),2), 1e-10);
    T    = max(k./max(eps,1e-12), C.eps.Ct*sqrt(nu./max(eps,1e-12)));
    SeE  = C.eps.Ce1*max(Pk,0)./max(T,1e-12);
    SpE  = C.eps.Ce2./max(T,1e-12);
    epsW = local_wall_eps(g, k, nu, ny, nz);
    epsNew = local_transport(g, V, W, nu + nut/C.eps.sigma, SeE, SpE, ...
                             wallIdx, epsW, N);
    eps = max((1-w)*eps + w*epsNew, 1e-10);

    % ---- streamwise momentum -------------------------------------------
    % Pi is fixed by the global force balance: with u_tau = 1 on a perimeter
    % of 2(1+AR) and cross-section area AR, Pi = (1+AR)/AR.
    %
    % DEFERRED CORRECTION. The turbulent shear stress cannot be left fully
    % explicit: with only nu implicit the balance gives U ~ Pi/nu and the
    % solve diverges immediately at any useful Reynolds number. An eddy
    % viscosity is added to the implicit operator and subtracted again from
    % the source, so it cancels exactly at convergence and the answer is set
    % by the stress field, not by nutM. nutM is the least-squares viscosity
    % implied by the CURRENT stresses, so this introduces no new constant.
    Pi   = (1 + AR)/AR;
    [duv_y, ~] = local_grad(g, R(:,4));
    [~, duw_z] = local_grad(g, R(:,5));
    nutM = ( abs(R(:,4).*Uy) + abs(R(:,5).*Uz) ) ./ max(Uy.^2 + Uz.^2, 1e-12);
    nutM = min(max(nutM, 0), 1e4*nu);
    SeU  = Pi - duv_y - duw_z - local_div(g, nutM, U);
    Unew = local_transport(g, V, W, nu + nutM, SeU, zeros(N,1), wallIdx, 0, N);
    U    = (1-w)*U + w*Unew;

    % ---- secondary flow --------------------------------------------------
    % Held frozen while the stress field establishes itself. Releasing it from
    % the initial guess feeds second derivatives of a stress field that is not
    % yet a solution into the vorticity source and blows the solve up.
    if cfg.secondary && it > cfg.nFreeze
        Sw   = local_vorticity_source(g, R);
        omxN = local_transport(g, V, W, nu + nutM, ...
                               Sw - local_div(g, nutM, omx), zeros(N,1), ...
                               wallIdx, 0, N);
        % Under-relax the vorticity as well as the streamfunction. The loop
        % stresses -> Sw -> omega_x -> (V,W) -> convection of stresses is
        % stiff; relaxing only psi leaves a sustained limit cycle rather than
        % a fixed point.
        omx  = (1-cfg.relaxOmx)*omx + cfg.relaxOmx*omxN;
        psiN = local_poisson(g, -omx, wallIdx, N);
        psi  = (1-cfg.relaxPsi)*psi + cfg.relaxPsi*psiN;
        [py, pz] = local_grad(g, psi);
        V = pz;  W = -py;
        V(wallIdx) = 0;  W(wallIdx) = 0;
    end

    res = max( norm(R(:)-Rold(:))/max(norm(R(:)),1e-12), ...
               norm(eps-epsOld)/max(norm(eps),1e-12) );
    if mod(it,100)==0
        hist.iter(end+1)=it;  hist.res(end+1)=res;
        if cfg.verbose, fprintf('  it %5d  res %.3e  Usmax %.5f\n', ...
                it, res, max(sqrt(V.^2+W.^2))/max(mean(U),1e-12)); end
    end
end

% ---- pack ---------------------------------------------------------------
k = 0.5*sum(R(:,1:3),2);
Ub = local_bulk(U, y, z, ny, nz, AR);
out = struct();
out.y = YY(:);  out.z = ZZ(:);  out.ny = ny;  out.nz = nz;  out.AR = AR;
out.U = U;  out.V = V;  out.W = W;  out.psi = psi;  out.omx = omx;
out.R = R;  out.k = k;  out.eps = eps;  out.alpha = alph;  out.Lambda = Lambda;
out.alphaY = alphY;  out.alphaZ = alphZ;  out.lam = lam;
out.LambdaCorner = Lambda(1);          % the (y=0, z=0) cell: both walls active
out.LambdaMax    = max(Lambda);
out.b = model.anisotropy(R, k);
out.Ub = Ub;  out.Retau = Re;  out.nu = nu;
out.Us = sqrt(V.^2 + W.^2);
out.UsMax_over_Ub = max(out.Us)/Ub;
[~, jc] = min(abs(z - AR));                  % spanwise symmetry plane
Us2 = reshape(out.Us, ny, nz);
out.UsCentre_over_Ub = max(Us2(:, jc))/Ub;
out.converged = res <= cfg.tol;  out.residual = res;  out.iterations = it;
out.history = hist;  out.cfg = cfg;
[~, out.nClipped] = model.realizability_project(R, C.num.tiny);
if cfg.verbose
    fprintf(['duct_rsm: AR=%g Retau=%g %s blocking=%d -> %s (%d it, res %.2e)\n' ...
             '  Us_max/Ub = %.5f   Us_centre/Ub = %.5f   clipped %d/%d\n'], ...
        AR, Re, cfg.model, cfg.blocking, ...
        local_tern(out.converged,'CONVERGED','NOT CONVERGED'), it, res, ...
        out.UsMax_over_Ub, out.UsCentre_over_Ub, out.nClipped, N);
end
end

% =========================================================================
function x = local_stretch(n, Lmax, s)
xi = linspace(0,1,n).';
x  = Lmax * (1 - tanh(s*(1-xi))/tanh(s));
x(1) = 0;  x(end) = Lmax;
end

function g = local_geometry(y, z)
%LOCAL_GEOMETRY  Index maps and non-uniform difference weights, built once.
ny = numel(y);  nz = numel(z);
g.ny = ny;  g.nz = nz;  g.N = ny*nz;
g.y = y;  g.z = z;
g.dym = [0; diff(y)];   g.dyp = [diff(y); 0];
g.dzm = [0; diff(z)];   g.dzp = [diff(z); 0];
g.id = reshape(1:g.N, ny, nz);
end

function d = local_div(g, Gam, f)
%LOCAL_DIV  div(Gam grad f) on the stretched grid, for deferred correction.
[fy, fz] = local_grad(g, f);
[qy, ~]  = local_grad(g, Gam.*fy);
[~, qz]  = local_grad(g, Gam.*fz);
d = qy + qz;
end

function [fy, fz] = local_grad(g, f)
%LOCAL_GRAD  Central differences on the stretched grid, one-sided at edges.
F  = reshape(f, g.ny, g.nz);
fy = zeros(g.ny, g.nz);  fz = zeros(g.ny, g.nz);
for i = 2:g.ny-1
    dm = g.dym(i); dp = g.dyp(i);
    fy(i,:) = (dm^2*F(i+1,:) - dp^2*F(i-1,:) + (dp^2-dm^2)*F(i,:)) / (dm*dp*(dm+dp));
end
fy(1,:)   = (F(2,:)   - F(1,:))     / g.dyp(1);
fy(end,:) = (F(end,:) - F(end-1,:)) / g.dym(end);
for j = 2:g.nz-1
    dm = g.dzm(j); dp = g.dzp(j);
    fz(:,j) = (dm^2*F(:,j+1) - dp^2*F(:,j-1) + (dp^2-dm^2)*F(:,j)) / (dm*dp*(dm+dp));
end
fz(:,1)   = (F(:,2)   - F(:,1))     / g.dzp(1);
fz(:,end) = (F(:,end) - F(:,end-1)) / g.dzm(end);
fy = fy(:);  fz = fz(:);
end

function X = local_transport_multi(g, V, W, Gam, SeAll, Sp, wallIdx, N)
%LOCAL_TRANSPORT_MULTI  Same operator, several right-hand sides.
%   Used for the six Reynolds stresses, which share V, W, Gam and Sp.
[A, b0] = local_assemble(g, V, W, Gam, SeAll(:,1), Sp, wallIdx, 0, N);
nRhs = size(SeAll,2);
B = repmat(b0, 1, nRhs);
interior = true(N,1);  interior(wallIdx) = false;
sym = [g.id(end,:).'; g.id(:,end)];
interior(sym) = false;
for m = 1:nRhs
    B(interior, m) = SeAll(interior, m);
end
X = A\B;
end

function phi = local_transport(g, V, W, Gam, Se, Sp, wallIdx, bcWall, N)
%LOCAL_TRANSPORT  Solve V phi_y + W phi_z = div(Gam grad phi) + Se - Sp phi
%   Dirichlet at the walls, zero-gradient (symmetry) at y=1 and z=AR.
%   Convection is first-order upwind: the secondary velocities are small and
%   robustness matters more than formal order here.
[A, b] = local_assemble(g, V, W, Gam, Se, Sp, wallIdx, bcWall, N);
phi = A\b;
end

function phi = local_poisson(g, rhs, wallIdx, N)
%LOCAL_POISSON  lap(psi) = rhs with psi = 0 on every boundary.
%   psi = 0 on the walls (no through-flow) AND on the symmetry planes, since
%   the secondary flow cannot cross them either.
[A, b] = local_assemble(g, zeros(N,1), zeros(N,1), ones(N,1), -rhs, ...
                        zeros(N,1), wallIdx, 0, N);
% override symmetry rows with Dirichlet psi = 0
symIdx = [g.id(end,:).'; g.id(:,end)];
A(symIdx,:) = 0;
A(sub2ind(size(A), symIdx, symIdx)) = 1;
b(symIdx) = 0;
phi = A\b;
end

function [A, b] = local_assemble(g, V, W, Gam, Se, Sp, wallIdx, bcWall, N)
%LOCAL_ASSEMBLE  Sparse operator for the cross-plane transport equation.
%   Fully vectorised. The node-by-node version this replaces was the solver's
%   bottleneck by a wide margin - roughly 4 assemblies per iteration times
%   ny*nz interpreted loop passes - and made the aspect-ratio sweep
%   unaffordable. The stencil and the boundary treatment are unchanged.
ny = g.ny;  nz = g.nz;  id = g.id;
if isscalar(bcWall), bcWall = bcWall*ones(N,1); end

% Boundary classification. Dirichlet where wallIdx says so; EVERY other
% boundary node gets zero normal gradient. This has to be general rather than
% "symmetry = last row/column": the per-wall alpha fields impose Dirichlet on
% ONE wall only, so the opposite wall becomes a Neumann boundary. Hard-coding
% symmetry to i=ny/j=nz leaves those rows empty and the matrix singular.
isWall = false(ny,nz);  isWall(wallIdx) = true;
isBnd  = false(ny,nz);
isBnd(1,:) = true;  isBnd(ny,:) = true;  isBnd(:,1) = true;  isBnd(:,nz) = true;
isNeu  = isBnd & ~isWall;
isInt  = ~isBnd;

% ---- interior stencil ---------------------------------------------------
ii = (2:ny-1).';  jj = 2:nz-1;
% Orientation matters: g.dym/g.dzm are stored as columns, and MATLAB gives a
% vector index the orientation of the SOURCE, so g.dzm(jj) comes back as a
% column even though jj is a row. Broadcasting that against the
% (ny-2)x(nz-2) coefficient arrays is silently wrong whenever ny == nz - the
% dimensions match and no error is raised. Force the spanwise weights to rows.
dym = reshape(g.dym(ii), [], 1);  dyp = reshape(g.dyp(ii), [], 1);
dzm = reshape(g.dzm(jj), 1, []);  dzp = reshape(g.dzp(jj), 1, []);
dyc = 0.5*(dym+dyp);              dzc = 0.5*(dzm+dzp);

Gm = reshape(Gam, ny, nz);
Gc = Gm(ii,jj);
gS = 0.5*(Gc + Gm(ii-1,jj));   gN = 0.5*(Gc + Gm(ii+1,jj));
gW = 0.5*(Gc + Gm(ii,jj-1));   gE = 0.5*(Gc + Gm(ii,jj+1));

aS = gS./(dym.*dyc);   aN = gN./(dyp.*dyc);
aW = gW./(dzm.*dzc);   aE = gE./(dzp.*dzc);

Vm = reshape(V, ny, nz);  Wm = reshape(W, ny, nz);
vp = Vm(ii,jj);           wp = Wm(ii,jj);
aS = aS + max(vp,0)./dyc; aN = aN + max(-vp,0)./dyc;
aW = aW + max(wp,0)./dzc; aE = aE + max(-wp,0)./dzc;

Spm = reshape(Sp, ny, nz);
aP  = aS + aN + aW + aE + max(Spm(ii,jj),0);

pInt = id(ii,jj);
I = [pInt(:); pInt(:); pInt(:); pInt(:); pInt(:)];
J = [reshape(id(ii-1,jj),[],1); reshape(id(ii+1,jj),[],1); ...
     reshape(id(ii,jj-1),[],1); reshape(id(ii,jj+1),[],1); pInt(:)];
Sv = [-aS(:); -aN(:); -aW(:); -aE(:); aP(:)];

% ---- walls: Dirichlet ---------------------------------------------------
pW = find(isWall);
I = [I; pW];  J = [J; pW];  Sv = [Sv; ones(numel(pW),1)];

% ---- every other boundary: zero normal gradient ------------------------
% Each Neumann node is tied to its inward neighbour. Corner nodes belong to
% two boundaries; the y-direction is taken first so the choice is definite.
pS = find(isNeu);
[si, sj] = ind2sub([ny nz], pS);
qi = si;  qj = sj;
lo = (si == 1);   qi(lo) = 2;
hi = (si == ny);  qi(hi) = ny-1;
rest = ~(lo | hi);
qj(rest & (sj == 1))  = 2;
qj(rest & (sj == nz)) = nz-1;
qS = id(sub2ind([ny nz], qi, qj));
I = [I; pS; pS];  J = [J; pS; qS];
Sv = [Sv; ones(numel(pS),1); -ones(numel(pS),1)];

A = sparse(I, J, Sv, N, N);

b = zeros(N,1);
b(isInt) = Se(isInt);
b(isWall) = bcWall(isWall);
end

function a = local_solve_alpha(g, L, wallIdx, N)
%LOCAL_SOLVE_ALPHA  alpha - L^2 lap(alpha) = 1, alpha = 0 on the walls.
%
%   Solved in the form  alpha/L^2 - lap(alpha) = 1/L^2, i.e. unit diffusivity
%   with 1/L^2 as both the linear sink and the source.
%
%   NOT as alpha - div(L^2 grad alpha) = 1. The two agree only where L is
%   constant - they differ by grad(L^2).grad(alpha) - and L varies by orders of
%   magnitude across the buffer layer, exactly where the blending function
%   matters. Measured against OpenFOAM's own EB-RSM on the same duct, the
%   divergence form put alpha at 0.425 where EB-RSM has f = 0.839 (y+ = 31),
%   so the weight alpha^3 on the homogeneous pressure-strain was eight times
%   too small and the wall-normal stress was starved. Manceau (2015) Eq. C.8.
invL2 = 1 ./ max(L.^2, 1e-30);
a = local_transport(g, zeros(N,1), zeros(N,1), ones(N,1), invL2, invL2, ...
                    wallIdx, 0, N);
a = min(max(a,0),1);
end

function Sw = local_vorticity_source(g, R)
%LOCAL_VORTICITY_SOURCE  Curl of the Reynolds-stress force in the cross-plane.
%
%   This term is the entire reason secondary flow of the second kind exists.
%   It vanishes identically for an isotropic eddy viscosity - which is why
%   k-epsilon predicts no secondary flow at all - and it is what the
%   anisotropy of this closure has to get right.
%
%   Written as curl(F) with F the stress divergence,
%       F_y = -( d<vv>/dy + d<vw>/dz )
%       F_z = -( d<vw>/dy + d<ww>/dz )
%       Sw  = dF_z/dy - dF_y/dz
%   which is algebraically the same as
%       (d2/dz2 - d2/dy2)<vw> + d2/dydz(<vv> - <ww>)
%   but far better conditioned: every stress is differentiated once before
%   anything is differentiated twice. Applying the first-derivative operator
%   twice to the SAME field on a wall-clustered grid amplifies near-wall noise
%   enough to drive a spurious secondary flow several times too strong.
[vv_y, ~]    = local_grad(g, R(:,2));
[vw_y, vw_z] = local_grad(g, R(:,6));
[~, ww_z]    = local_grad(g, R(:,3));

Fy = -(vv_y + vw_z);
Fz = -(vw_y + ww_z);

[Fz_y, ~] = local_grad(g, Fz);
[~, Fy_z] = local_grad(g, Fy);
Sw = Fz_y - Fy_z;
end

function epsW = local_wall_eps(g, k, nu, ny, nz)
%LOCAL_WALL_EPS  eps = 2 nu k / d^2 at the first cell off each wall.
K = reshape(k, ny, nz);
epsW = zeros(ny, nz);
epsW(1,:) = 2*nu*K(2,:)/max(g.y(2)^2, 1e-30);
epsW(:,1) = 2*nu*K(:,2)/max(g.z(2)^2, 1e-30);
epsW(1,1) = max(epsW(1,2), epsW(2,1));
epsW = epsW(:);
end

function Ub = local_bulk(U, y, z, ny, nz, AR)
Um = reshape(U, ny, nz);
Ub = trapz(z, trapz(y, Um, 1)) / (1*AR);
end

function v = local_tern(c,a,b), if c, v=a; else, v=b; end, end

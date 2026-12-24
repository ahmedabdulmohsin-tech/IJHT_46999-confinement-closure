function out = channel_rsm(cfg)
%CHANNEL_RSM  Fully developed plane-channel Reynolds-stress solver (1-D).
%
%   out = solver1d2d.channel_rsm(solver1d2d.channel_config(...))
%
%   PURPOSE (this is Stage C / WP4 of the plan)
%   This solver exists so that the closure can be verified INDEPENDENTLY of
%   OpenFOAM. If this and the OpenFOAM implementation disagree on the same
%   case, the bug is in the C++ code, not in the model. Skipping this step is
%   the usual reason a new closure cannot be debugged.
%
%   NON-DIMENSIONALISATION
%     y in [0,1] (half channel), u_tau = 1, delta = 1, nu = 1/Retau.
%     Total shear stress balance:  nu dU/dy - <u'v'> = 1 - y.
%
%   EQUATIONS SOLVED
%     - algebraic U from the total-stress balance
%     - 4 Reynolds-stress transport equations (11, 22, 33, 12)
%     - dissipation-rate equation
%     - elliptic-blending equation for alpha
%
%   MODELLING
%     phi_ij = phi_ij^h (LRR or SSG)  +  phi_ij,B (blocking, this work)
%     eps_ij = (1-alpha^3) eps R_ij/k + alpha^3 (2/3) eps d_ij
%     diffusion: Daly-Harlow generalised gradient diffusion
%
%   METHOD
%     Segregated, under-relaxed, implicit tridiagonal sweeps to steady state.
%     Realizability is projected after every stress update.

C    = cfg.constants;
Re   = cfg.Retau;
nu   = 1/Re;
N    = cfg.N;

% ---- grid: tanh clustering toward the wall -----------------------------
xi = linspace(0, 1, N).';
y  = 1 - tanh(cfg.stretch*(1-xi))/tanh(cfg.stretch);
y(1) = 0; y(end) = 1;
dy = diff(y);

% ---- initial guess (mixing length) -------------------------------------
yp   = y*Re;
lm   = 0.41*y .* (1 - exp(-yp/26));
dUdy = (1 - y) ./ max(nu + lm.^2 .* 1.0, 1e-12);
U    = cumtrapz(y, dUdy);
k    = max(0.5*(1-y).*(1 - exp(-yp/25)).^2 * 4.0, 1e-8);
eps  = max(k.^1.5 ./ max(0.41*y + 1e-4, 1e-4), 1e-8);
R    = [1.2*k, 0.35*k, 0.45*k, -0.5*(1-y).*(1-exp(-yp/25)).^2, zeros(N,1), zeros(N,1)];
alph = 1 - exp(-yp/30);

hist = struct('iter', [], 'res', []);
res  = inf;  it = 0;  w = cfg.relax;

while it < cfg.maxIter && res > cfg.tol
    it = it + 1;
    Rold = R;  epsOld = eps;

    k   = max(0.5*sum(R(:,1:3),2), 1e-10);
    T   = max(k./max(eps,1e-12), C.eps.Ct*sqrt(nu./max(eps,1e-12)));
    L   = C.eps.CL * max( k.^1.5 ./ max(eps,1e-12), ...
                          C.eps.Ceta*(nu^3./max(eps,1e-12)).^0.25 );

    % ---- alpha: alpha - L^2 alpha'' = 1, alpha(0)=0, alpha'(1)=0 -------
    alph = local_solve_alpha(y, dy, L);
    a3   = alph.^3;

    % ---- mean velocity from exact total-stress balance -----------------
    dUdy = ((1 - y) + R(:,4)) / nu;
    U    = cumtrapz(y, dUdy);

    % ---- production ----------------------------------------------------
    P11 = -2*R(:,4).*dUdy;
    P22 =  zeros(N,1);
    P33 =  zeros(N,1);
    P12 = -R(:,2).*dUdy;
    Pk  = 0.5*(P11 + P22 + P33);

    % ---- homogeneous pressure-strain -----------------------------------
    S  = zeros(N,6); S(:,4) = 0.5*dUdy;
    Om = zeros(N,3); Om(:,1) = 0.5*dUdy;
    switch upper(cfg.model)
        case 'LRR', phiH = model.phi_LRR(R, eps, k, S, Om, C);
        case 'SSG', phiH = model.phi_SSG(R, eps, k, S, Om, C);
    end

    % ---- blocking term (THIS WORK) --------------------------------------
    if cfg.blocking
        lam    = model.blocking_measure(alph, C);        % [N x 1], one wall
        Lambda = model.lambda_confinement(lam, C);       % = lam for one wall
        nW     = zeros(N,3,1); nW(:,2,1) = 1;            % wall normal = +y
        % One wall, so the normalised weight is identically 1 and the term is
        % CB*Lambda*(eps/k)*bracket = CB*(1-alpha^3)*(eps/k)*bracket, which
        % with CB = 5 is EB-RSM's near-wall redistribution exactly.
        phiB   = model.phi_blocking(R, eps, k, nW, ones(N,1), Lambda, C);
    else
        phiB   = zeros(N,6);
        Lambda = zeros(N,1);
        lam    = zeros(N,1);
    end
    % Elliptic blending of the HOMOGENEOUS part. DEFAULT ON - see
    % channel_config, which sets blendPhiH = true. (This comment previously
    % said "default off", left over from when it was; keeping it accurate
    % matters because confinementRSM.C always forms a3*phiH + phiB, so a false
    % setting here would silently break the RULE 4 correspondence between the
    % two implementations.)
    % When on, phi^h is damped by alpha^3 so it vanishes at the wall, matching
    % how epsIJ below is already blended.
    if cfg.blendPhiH
        phi = a3.*phiH + phiB;
    else
        phi = phiH + phiB;
    end

    % ---- dissipation tensor (elliptic-blended) --------------------------
    epsIJ = zeros(N,6);
    for m = 1:6
        dv = double(m <= 3);
        epsIJ(:,m) = (1-a3).*eps.*R(:,m)./max(k,1e-12) + a3.*eps.*(2/3).*dv;
    end

    % ---- turbulent diffusivity (Daly-Harlow, wall-normal component) -----
    nut = C.eps.Cmu * max(R(:,2),1e-12) .* T;

    % ---- solve the four stress components -------------------------------
    % Source splitting:  d/dy(D dR/dy) + Se - Sp*R = 0
    % Everything LINEAR IN R (dissipation, slow redistribution, the diagonal
    % part of the blocking operator) goes into Sp so the tridiagonal system
    % stays diagonally dominant. Treating them explicitly diverges - that is
    % not a tuning issue, it is a stability requirement.
    Pv  = [P11 P22 P33 P12];
    switch upper(cfg.model)
        case 'LRR', Cslow = C.LRR.C1;
        case 'SSG', Cslow = C.SSG.C1/2 + C.SSG.C1s*max(Pk,0)./max(eps,1e-12)/2;
    end
    SpSlow = Cslow .* eps ./ max(k,1e-12);        % from -C1 (eps/k) R
    if cfg.blendPhiH
        % phi^h was damped by alpha^3 above, so the part of it that is linear
        % in R must be damped here too, or the implicit split no longer
        % matches the source it is meant to linearise.
        SpSlow = a3 .* SpSlow;
    end
    SpDiss = (1-a3) .* eps ./ max(k,1e-12);       % from eps_ij = (1-a3) eps R/k
    SpBlk  = zeros(N,1);
    if cfg.blocking
        % Weight is 1 for a single wall, so the linear coefficient is
        % CB*Lambda - not CB*Lambda*lam, which double-counted the measure.
        SpBlk = C.blocking.CB .* Lambda .* eps ./ max(k,1e-12);
    end

    for m = 1:4
        dv  = double(m <= 3);
        % explicit remainder = full source minus the implicit part already
        % accounted for through Sp*R
        Se  = Pv(:,m) + phi(:,m) - epsIJ(:,m) ...
              + (SpSlow + SpDiss + SpBlk).*R(:,m);
        Sp  = SpSlow + SpDiss + SpBlk;
        Rnew = local_diffuse(y, dy, nu + nut, Se, Sp, 0);
        R(:,m) = (1-w)*R(:,m) + w*Rnew;
    end
    R(:,1:3) = max(R(:,1:3), 1e-12);
    R(:,4)   = min(R(:,4), 0);            % <u'v'> <= 0 in this configuration
    if mod(it, cfg.realizEvery) == 0
        R = model.realizability_project(R, C.num.tiny);
    end

    % ---- dissipation-rate equation --------------------------------------
    k     = max(0.5*sum(R(:,1:3),2), 1e-10);
    T     = max(k./max(eps,1e-12), C.eps.Ct*sqrt(nu./max(eps,1e-12)));
    SeE   = C.eps.Ce1.*max(Pk,0) ./ max(T,1e-12);
    SpE   = C.eps.Ce2 ./ max(T,1e-12);
    epsW  = 2*nu*k(2)/max(y(2)^2,1e-12);
    epsNew = local_diffuse(y, dy, nu + nut/C.eps.sigma, SeE, SpE, epsW);
    eps    = max((1-w)*eps + w*epsNew, 1e-10);

    % ---- convergence -----------------------------------------------------
    res = max( norm(R(:)-Rold(:))/max(norm(R(:)),1e-12), ...
               norm(eps-epsOld)/max(norm(eps),1e-12) );
    if mod(it,2000)==0
        hist.iter(end+1) = it;  hist.res(end+1) = res;
        if cfg.verbose, fprintf('  it %6d   res %.3e\n', it, res); end
    end
end

% ---- pack ---------------------------------------------------------------
k   = 0.5*sum(R(:,1:3),2);
out = struct();
out.y       = y;      out.yplus = y*Re;    out.U = U;
out.R       = R;      out.k     = k;       out.eps = eps;
out.alpha   = alph;   out.Lambda = Lambda; out.nu = nu;
out.b       = model.anisotropy(R, k);
out.dUdy    = dUdy;
out.Retau   = Re;     out.converged = res <= cfg.tol;
out.residual= res;    out.iterations = it;  out.history = hist;
out.cfg     = cfg;
if cfg.verbose
    fprintf('channel_rsm: %s, blocking=%d, Retau=%g -> %s after %d iters (res %.2e)\n', ...
        cfg.model, cfg.blocking, Re, ternary(out.converged,'CONVERGED','NOT CONVERGED'), it, res);
end
end

% ========================================================================
function phi = local_diffuse(y, dy, D, Se, Sp, bcWall)
% Solve  d/dy( D dphi/dy ) + Se - Sp*phi = 0
% with phi(0) = bcWall and dphi/dy(end) = 0.
% Sp >= 0 guarantees diagonal dominance.
N  = numel(y);
Df = 0.5*(D(1:end-1) + D(2:end));
A  = zeros(N,3);  rhs = zeros(N,1);
A(1,2) = 1; rhs(1) = bcWall;
for i = 2:N-1
    dm = dy(i-1); dp = dy(i);  dc = 0.5*(dm+dp);
    aw = Df(i-1)/(dm*dc);  ae = Df(i)/(dp*dc);
    A(i,1) = -aw;  A(i,3) = -ae;  A(i,2) = aw + ae + max(Sp(i),0);
    rhs(i) = Se(i);
end
A(N,2) = 1; A(N,1) = -1; rhs(N) = 0;
phi = local_tridiag(A, rhs);
end

function x = local_tridiag(A, d)
n = numel(d);  cp = zeros(n,1);  dp = zeros(n,1);  x = zeros(n,1);
cp(1) = A(1,3)/A(1,2);  dp(1) = d(1)/A(1,2);
for i = 2:n
    m     = A(i,2) - A(i,1)*cp(i-1);
    cp(i) = A(i,3)/m;
    dp(i) = (d(i) - A(i,1)*dp(i-1))/m;
end
x(n) = dp(n);
for i = n-1:-1:1, x(i) = dp(i) - cp(i)*x(i+1); end
end

function a = local_solve_alpha(y, dy, L)
% alpha - L^2 alpha'' = 1 ; alpha(0) = 0 ; alpha'(end) = 0
N = numel(y);  A = zeros(N,3);  rhs = zeros(N,1);
A(1,2) = 1; rhs(1) = 0;
for i = 2:N-1
    dm = dy(i-1); dp = dy(i); dc = 0.5*(dm+dp);
    L2 = L(i)^2;
    aw = L2/(dm*dc);  ae = L2/(dp*dc);
    A(i,1) = -aw;  A(i,3) = -ae;  A(i,2) = 1 + aw + ae;
    rhs(i) = 1;
end
A(N,2) = 1; A(N,1) = -1; rhs(N) = 0;
a = min(max(local_tridiag(A, rhs), 0), 1);
end

function v = ternary(c,a,b), if c, v = a; else, v = b; end, end

% =========================================================================
% KNOWN STATE OF THIS SOLVER  (read before trusting any output)
% -------------------------------------------------------------------------
% VERIFIED in this repository:
%   * runs to a bounded, non-diverging state (the implicit Se/Sp splitting
%     above is what makes that true - explicit source treatment diverges)
%   * alpha -> 0 at the wall and -> 1 at the centreline
%   * Lambda -> 1 at the wall and -> 0 at the centreline
%   * phi_ij and phi_ij,B are exactly traceless (tests/test_traceless.m)
%   * R_ij stays realizable
%
% NOT YET VERIFIED, AND THIS IS THE ACTUAL RESEARCH WORK:
%   * quantitative agreement with Lee & Moser (2015) DNS. At the time of
%     writing the near-wall anisotropy is UNDER-predicted: R11 too low and
%     R22 too high relative to DNS at y+ ~ 15. Do not report any number from
%     this solver as a result until WP7 closes that gap.
%   * the near-wall dissipation-rate treatment is the standard EB blend and
%     has not been tuned for this closure
%   * convergence is slow (thousands of under-relaxed sweeps). Raising
%     'relax' above ~0.3 destabilises it.
%
% This file is scaffolding for WP4/WP7, not a validated result generator.
% =========================================================================

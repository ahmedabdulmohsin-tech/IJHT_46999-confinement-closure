function [b, info] = solve_asm(dns, opts)
%SOLVE_ASM  A priori b_ij from the closure, by weak-equilibrium (ASM).
%
%   [b, info] = apriori.solve_asm(dns, opts)
%
%   WHY THIS EXISTS.
%   Gate G4 scores C_tilde_ij against Modesti (2020), whose numbers are
%   component correlations of the ANISOTROPY TENSOR b_ij produced a priori by
%   a tensor-basis eddy-viscosity fit. apriori.correlation_Cij is written for
%   b_ij for the same reason. So to compare like with like, the second-moment
%   closure has to be made to PREDICT b_ij - scoring the modelled
%   pressure-strain against a DNS budget answers a different question and is
%   not comparable to 0.911 / 0.743.
%
%   The standard route is the weak-equilibrium (algebraic stress) assumption:
%   drop transport of the anisotropy, so the Reynolds-stress budget collapses
%   to a local balance
%
%       P_ij + phi_ij - eps_ij = 0
%
%   with the exact DNS mean gradients, k and epsilon injected. b_ij is then
%   whatever the closure implies pointwise, with no solver error in it - which
%   is exactly what "a priori" is supposed to isolate.
%
%   INPUT dns : struct with
%       .R      [N x 6]  used only for the initial guess
%       .k      [N x 1]  DNS turbulent kinetic energy
%       .eps    [N x 1]  DNS dissipation rate
%       .S      [N x 6]  DNS mean strain rate
%       .Om     [N x 3]  DNS mean rotation rate
%       .alpha  [N x 1]  elliptic-blending scalar (all walls) for eps_ij
%       .alphaW [N x W]  per-wall blending scalars   (optional, blocking on)
%       .n      [N x 3 x W] blocking directions      (optional, blocking on)
%
%   opts.model    'SSG' (default) or 'LRR'
%   opts.blocking true (default) - include phi_ij,B
%   opts.relax    under-relaxation, default 0.2
%   opts.maxIter  default 4000
%   opts.tol      default 1e-10
%
%   OUTPUT b [N x 6], info.converged / .residual / .iterations
%
%   k is held at the DNS value throughout: the equilibrium fixes the
%   ANISOTROPY, not the energy, and letting k float would smuggle a modelled
%   turbulent kinetic energy into what is meant to be an anisotropy test.

if nargin < 2, opts = struct(); end
if ~isfield(opts,'model'),    opts.model    = 'SSG';  end
if ~isfield(opts,'blocking'), opts.blocking = true;   end
if ~isfield(opts,'relax'),    opts.relax    = 0.2;    end
if ~isfield(opts,'maxIter'),  opts.maxIter  = 4000;   end
if ~isfield(opts,'tol'),      opts.tol      = 1e-10;  end
% Every sweep, not periodically. A projection applied every N sweeps is not
% part of the iteration map - the update pushes the state off the constraint
% and the projection snaps it back, for ever. That was the measured cause of
% the residual plateau at 8.1e-5; see model.realizability_project, which is now
% pre-screened and cheap enough to run every sweep.
if ~isfield(opts,'realizEvery'), opts.realizEvery = 1; end
if ~isfield(opts,'verbose'),  opts.verbose  = false;  end
% Allow the caller to supply a constants struct so the composition exponent
% can be varied without editing model.constants (which ships p = 2.0 on
% purpose until WP1 closes).
if isfield(opts,'constants') && ~isempty(opts.constants)
    C = opts.constants;
else
    C = model.constants();
end

N   = size(dns.R,1);
k   = max(dns.k(:),   1e-12);
eps = max(dns.eps(:), 1e-12);
S   = dns.S;   Om = dns.Om;
a3  = min(max(dns.alpha(:),0),1).^3;

% start from the DNS stresses; the fixed point is independent of this, but a
% physical start keeps the early iterations realizable
R = dns.R;

if opts.blocking
    lam = model.blocking_measure(dns.alphaW, C);
    Lam = model.lambda_confinement(lam, C);
    pw  = C.blocking.p;
    wnum = lam.^pw;
    wgt  = wnum ./ max(sum(wnum,2), 1e-30);   % normalised, sum = 1
else
    Lam = zeros(N,1);
end

% Sp below is a PRECONDITIONER, not part of the model: the update is
% R <- R + w*(P + phi - eps_ij)/Sp, so at the fixed point the bracket is zero
% and R is independent of Sp. Sp controls only how fast the iteration gets
% there, never where it lands.
%
% Bounding the production Jacobian by adding 2||dU_i/dx_j|| to Sp was tried and
% rejected. It did not touch the residual plateau (that was the periodic
% realizability projection, see model.realizability_project), and near the wall
% ||dU/dx|| ~ 1000, so it inflated Sp by an order of magnitude there and slowed
% those cells to a crawl. The plateau and the slow tail have different causes;
% only the first one was real.

res = inf;  it = 0;  w = opts.relax;
while it < opts.maxIter && res > opts.tol
    it = it + 1;
    Rold = R;

    [P, Pk] = model.production(R, S, Om);
    switch upper(opts.model)
        case 'LRR', phiH = model.phi_LRR(R, eps, k, S, Om, C);
        case 'SSG', phiH = model.phi_SSG(R, eps, k, S, Om, C);
    end
    if opts.blocking
        phiB = model.phi_blocking(R, eps, k, dns.n, wgt, Lam, C);
    else
        phiB = zeros(N,6);
    end
    % Same alpha^3 blending of the homogeneous part the solvers use.
    phi = a3.*phiH + phiB;

    epsIJ = zeros(N,6);
    for m = 1:6
        dv = double(m <= 3);
        epsIJ(:,m) = (1-a3).*eps.*R(:,m)./k + a3.*eps.*(2/3).*dv;
    end

    % Implicit coefficient: everything linear in R, so the fixed point is
    % stable for modest relaxation.
    switch upper(opts.model)
        case 'LRR', Cslow = C.LRR.C1*ones(N,1);
        case 'SSG', Cslow = C.SSG.C1/2 + C.SSG.C1s*max(Pk,0)./eps/2;
    end
    Sp = a3.*Cslow.*eps./k + (1-a3).*eps./k;
    if opts.blocking
        Sp = Sp + C.blocking.CB.*Lam.*eps./k;
    end

    resid = P + phi - epsIJ;                   % zero at equilibrium
    R = R + w * resid ./ max(Sp, 1e-30);

    % keep the state physical without ever forcing the answer
    R(:,1:3) = max(R(:,1:3), 1e-14);
    % Realizability projection is an eigen-decomposition PER POINT. Calling it
    % every iteration costs N eig() calls per sweep - 65536 x 6000 here, which
    % simply never finishes. Apply it periodically and once at the end; the
    % clip above keeps the normal stresses positive in between.
    if mod(it, opts.realizEvery) == 0
        R = model.realizability_project(R, C.num.tiny);
    end

    % hold k at the DNS value: renormalise the trace, keep the anisotropy
    kR = 0.5*sum(R(:,1:3),2);
    R  = R .* (k./max(kR,1e-30));

    res = norm(R(:)-Rold(:))/max(norm(R(:)),1e-30);
    if opts.verbose && mod(it,200) == 0
        fprintf('    asm it %5d  res %.3e\n', it, res);
    end
end
R  = model.realizability_project(R, C.num.tiny);
kR = 0.5*sum(R(:,1:3),2);
R  = R .* (k./max(kR,1e-30));

b = model.anisotropy(R, 0.5*sum(R(:,1:3),2));
info = struct('converged', res <= opts.tol, 'residual', res, ...
              'iterations', it, 'Lambda', Lam, 'R', R);
end

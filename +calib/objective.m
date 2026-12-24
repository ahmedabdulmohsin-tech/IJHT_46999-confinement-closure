function [r, aux] = objective(x, cases, opts)
%OBJECTIVE  Residual vector for the a priori calibration of the blocking term.
%
%   r = calib.objective(x, cases)
%
%   WHAT IS FITTED, AND AGAINST WHAT.
%   The closure is made to predict the anisotropy tensor b_ij a priori through
%   the weak-equilibrium algebraic-stress relation (apriori.solve_asm), with
%   exact DNS mean gradients, k and epsilon injected. The residual is the
%   error against the DNS b_ij on the calibration case. This mirrors how the
%   reference literature calibrates - Modesti (2020, Theor. Comput. Fluid Dyn.
%   34) fits tensor-basis coefficients by least squares to the same DNS
%   quantity - so the fitted constant and the resulting correlations are
%   directly comparable with published numbers.
%
%   AREA WEIGHTING IS NOT OPTIONAL. DNS duct grids cluster towards the walls,
%   so a plain sum over points weights by cell density rather than by area and
%   is a different quantity from the cross-section average the reference
%   papers define. Unweighted, the b_23 correlation drifts 18% simply by
%   changing the sampling stride; area-weighted it is stable to 0.5%.
%
%   PER-COMPONENT NORMALISATION. b_23 is roughly two orders of magnitude
%   smaller than b_11, so an unnormalised least-squares fit is dominated by
%   b_11 and effectively ignores the component that drives secondary flow.
%   Each component is scaled by its own DNS r.m.s. so all six carry
%   comparable weight.
%
%   THE RDT CORNER ANCHOR IS APPENDED AS A WEIGHTED RESIDUAL, so the optimiser
%   cannot buy accuracy by abandoning the theoretical constraint that
%   justifies the model. If it fires, report it - do not silence it.
%
%   opts.freeParams : cellstr subset of {'CB','p','nExp'} that x refers to.
%       Default {'CB'}. p is fixed by the two RDT anchors and nExp by
%       consistency with the EB-RSM blending function, so neither is a free
%       fitting parameter; calibrating them would break the reduction to
%       published EB-RSM at a single wall.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'cornerWeight'), opts.cornerWeight = 50;    end
if ~isfield(opts,'model'),        opts.model = 'SSG';        end
if ~isfield(opts,'freeParams'),   opts.freeParams = {'CB'};  end
if ~isfield(opts,'asm'),          opts.asm = struct();       end
% Base constants for everything NOT being fitted. Without this the fixed
% parameters silently revert to model.constants - which still ships the
% placeholder p = 2.0 - so the RDT-derived exponent would be lost and the
% corner-anchor penalty would fire on every evaluation.
if ~isfield(opts,'C0') || isempty(opts.C0), opts.C0 = model.constants(); end

C = calib.unpack_params(x, opts.freeParams, opts.C0);

r = [];
for i = 1:numel(cases)
    d  = cases(i);
    bD = model.anisotropy(d.R, d.k);
    ok = d.k > 1e-6*max(d.k);

    o = opts.asm;
    o.model    = opts.model;
    o.blocking = true;
    o.constants = C;
    if ~isfield(o,'relax'),   o.relax   = 0.10;  end
    if ~isfield(o,'maxIter'), o.maxIter = 8000;  end
    if ~isfield(o,'tol'),     o.tol     = 1e-9;  end
    b = apriori.solve_asm(d, o);

    w = ones(sum(ok),1);
    if isfield(d,'area'), w = d.area(ok); end
    w = w / sum(w);

    for m = 1:6
        e   = b(ok,m) - bD(ok,m);
        sc  = sqrt(sum(w .* (bD(ok,m) - sum(w.*bD(ok,m))).^2));
        if sc <= 0, continue; end
        r = [r; sqrt(w) .* e / sc]; %#ok<AGROW>
    end
end

% --- theoretical anchor as a soft constraint ---------------------------
% The assignment has to happen INSIDE the evalc string: evalc returns the
% captured TEXT, so "[~, rep] = evalc('f(x)')" binds rep to nothing useful and
% errors on first use. (That form was in the original file and had never run.)
rep = local_corner(C.blocking.p);
r = [r; opts.cornerWeight * (rep.A2_predicted - rep.A2_target)];

if nargout > 1
    aux.cornerErr = rep.absErr;
    aux.nResid    = numel(r);
end
end

function rep = local_corner(p) %#ok<STOUT,INUSD>
%LOCAL_CORNER  check_corner_limit with its printing and warning suppressed.
%   The unverified-anchor warning is correct and must keep firing elsewhere,
%   but inside an optimiser it would be emitted thousands of times.
%   'rep' is assigned and 'p' consumed inside the evalc string, which the
%   static analyser cannot see - hence the suppressions on the signature.
ws = warning('off','symderiv:unverifiedAnchor');
c  = onCleanup(@() warning(ws)); %#ok<NASGU>
evalc('[~, rep] = symderiv.check_corner_limit(p);');
end

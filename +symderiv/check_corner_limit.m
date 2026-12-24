function [pass, report] = check_corner_limit(p_override)
%CHECK_CORNER_LIMIT  Consistency test: is the power mean implemented as claimed?
%
%   READ THIS BEFORE QUOTING THE RESULT.
%
%   THIS IS A CODE-CONSISTENCY CHECK, NOT A VALIDATION OF THE PHYSICS.
%   p is DEFINED as ln2 / ln[(A2-1)/(A1-1)] by symderiv.solve_p_from_anchors.
%   The quantity compared below, Lambda(corner) = 2^(1/p), is therefore equal
%   to (A2-1)/(A1-1) identically, by construction. Passing means the code
%   implements the power mean it claims to; it does NOT mean the RDT basis is
%   right, and it must never be reported as reproducing the Nagata corner value
%   from theory. The same caveat applies to the OpenFOAM field value of Lambda
%   in a corner: agreeing with 2^(1/p) shows the two implementations agree, and
%   nothing more.
%
%   Nagata, Hunt, Sakai & Suzuki, J. Fluid Mech. 646:499-526 report that
%   isotropic turbulence blocked by two perpendicular rigid surfaces has, in
%   the corner, a wall-parallel variance amplification of 2.121 that does not
%   depend on the spectrum. That value (A2) is CONFIRMED from the abstract.
%   A1, the single-wall value, is NOT - it is an unverified guess and a WP1
%   output, so the exponent p derived from the pair is unverified too. A real
%   test of the physics requires deriving A1, which is what WP1 is for.
%
%   [pass, report] = symderiv.check_corner_limit()
%   [pass, report] = symderiv.check_corner_limit(p)   % try a specific exponent

C = model.constants();
if nargin > 0 && ~isempty(p_override), C.blocking.p = p_override; end

A1 = C.anchor.singleWallAmplification;
A2 = C.anchor.cornerAmplification;

% single wall, at the wall: lam = 1  ->  Lambda = 1
L1 = model.lambda_confinement(1, C);
% corner: both walls at contact, lam = [1 1]  ->  Lambda = 2^(1/p)
L2 = model.lambda_confinement([1 1], C);

A2_pred = 1 + (A1 - 1) * (L2 / L1);
err     = abs(A2_pred - A2);
pass    = err <= C.anchor.cornerTol;

report = struct('A1_assumed', A1, 'A2_target', A2, 'A2_predicted', A2_pred, ...
                'absErr', err, 'tol', C.anchor.cornerTol, ...
                'p_used', C.blocking.p, 'Lambda_corner', L2, ...
                'singleWallVerified', C.anchor.singleWallVerified);

fprintf('check_corner_limit:\n');
fprintf('  p                = %.4f\n', C.blocking.p);
fprintf('  Lambda(corner)   = %.4f\n', L2);
fprintf('  A2 predicted     = %.4f\n', A2_pred);
fprintf('  A2 target        = %.4f  (Nagata et al. 2010)\n', A2);
fprintf('  |error|          = %.4f  (tol %.3f)\n', err, C.anchor.cornerTol);
if pass, verdict = 'PASS'; else, verdict = 'FAIL'; end
fprintf('  RESULT           = %s\n', verdict);
if ~C.anchor.singleWallVerified
    warning('symderiv:unverifiedAnchor', ...
      ['The single-wall amplification A1 = %.3f is UNVERIFIED. This test is ' ...
       'only as trustworthy as that number. Read Hunt & Graham (1978) and ' ...
       'set C.anchor.singleWallVerified = true once confirmed.'], A1);
end
end

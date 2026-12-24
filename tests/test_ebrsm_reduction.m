function test_ebrsm_reduction()
%TEST_EBRSM_REDUCTION  The single-wall limit must BE EB-RSM, not resemble it.
%
%   confinementRSM.C cites "tests/test_ebrsm_reduction" as the guard on its
%   EBRSM branch. That test did not exist. Its absence hid a framing error that
%   invalidated a whole ablation, so it is written here.
%
%   WHAT THE MODEL ACTUALLY DOES.
%   The blocking term reuses EB-RSM's own near-wall redistribution bracket and
%   only replaces its coefficient:
%
%       EB-RSM     phi^W_ij = -5 (1 - f^3) (eps/k) [ bracket ]
%       this model phi^B_ij = -CB Lambda  (eps/k) [ bracket ]
%
%   With nExp = 3 the per-wall blocking measure is lam = 1 - alpha^3, which is
%   EB-RSM's weight exactly, and for ONE wall the power mean is the identity,
%   Lambda = (lam^p)^(1/p) = lam, for every p. So the two coefficients coincide
%   when, and only when, CB = 5.
%
%   WHY THIS MATTERS MORE THAN IT LOOKS.
%   It follows that CB = 0 does NOT switch off "the new term" and leave EB-RSM
%   behind - it deletes EB-RSM's near-wall redistribution altogether, which is
%   a far more destructive ablation than intended. Measured in the plane
%   channel at Re_tau = 395, at fixed bulk velocity:
%
%       stock EB-RSM        u_tau^2 = 0.9952   (U_b/u_tau  17.59, DNS 17.55)
%       this model, CB = 0  u_tau^2 = 2.0589   (U_b/u_tau  12.23, -30%)
%
%   The correct ablation baseline is CB = 5 with a SINGLE wall group. The
%   model's claim then rests only on the multi-wall composition, which is what
%   model.lambda_confinement carries and what this test deliberately does not
%   constrain.

C = model.constants();

% ---- 1. one wall: the power mean is the identity, whatever p ------------
% If this fails, the single-wall limit depends on the composition exponent,
% and "reduces to EB-RSM at a single wall" is not a statement that can hold.
lam = (0:0.05:1).';
for p = [0.5 0.8585 1 2 3.7]
    Cp = C;  Cp.blocking.p = p;
    Lam = model.lambda_confinement(lam, Cp);
    assert(max(abs(Lam - lam)) < 1e-12, 'model:reduction:pLeak', ...
        ['Single-wall Lambda must equal the per-wall blocking measure for ' ...
         'every p; p = %g gave a max deviation of %.3e.'], ...
        p, max(abs(Lam - lam)));
end

% ---- 2. the coefficient must equal EB-RSM's 5 (1 - alpha^3) -------------
alpha = (0:0.02:1).';
Cr = C;  Cr.blocking.nExp = 3.0;  Cr.blocking.CB = 5.0;
lam = model.blocking_measure(alpha, Cr);
Lam = model.lambda_confinement(lam, Cr);
coefModel = Cr.blocking.CB * Lam;
coefEBRSM = 5.0 * (1 - alpha.^3);          % Manceau (2015) Eq. C.2 weight
err = max(abs(coefModel - coefEBRSM));
assert(err < 1e-12, 'model:reduction:coefficient', ...
    ['At a single wall with CB = 5, nExp = 3 the blocking coefficient must ' ...
     'equal EB-RSM''s 5(1-alpha^3) exactly; max deviation %.3e.'], err);

% ---- 3. nExp = 3 is what makes it exact --------------------------------
% Guards against someone "tuning" nExp: any other exponent breaks the
% reduction, and the model would then no longer contain EB-RSM as a limit.
Cn = Cr;  Cn.nExp = 2.0;  Cn.blocking.nExp = 2.0;
lam2 = model.blocking_measure(alpha, Cn);
assert(max(abs(5*lam2 - coefEBRSM)) > 1e-3, 'model:reduction:nExpInert', ...
    'nExp is not actually controlling the reduction - check blocking_measure.');

% ---- 4. CB = 0 is NOT EB-RSM, and must not be described as such ---------
% The positive statement of the bug this test exists for.
C0 = Cr;  C0.blocking.CB = 0;
coef0 = C0.blocking.CB * model.lambda_confinement(lam, C0);
assert(all(coef0 == 0), 'model:reduction:cbZero', 'CB = 0 must zero the term.');
assert(max(coefEBRSM) > 1, 'model:reduction:baseline', ...
    ['CB = 0 removes a coefficient that reaches %.2f at the wall: it is the ' ...
     'deletion of EB-RSM''s near-wall redistribution, not a neutral ' ...
     'baseline.'], max(coefEBRSM));

% ---- 5. the multi-wall case must genuinely differ ----------------------
% Otherwise there is no model here beyond EB-RSM.
Cm = Cr;  Cm.blocking.p = 0.8585;
corner = model.lambda_confinement([1 1], Cm);
single = model.lambda_confinement(1, Cm);
assert(corner > single*1.5, 'model:reduction:noComposition', ...
    ['Two-wall composition must exceed the single-wall value substantially; ' ...
     'got %.4f vs %.4f.'], corner, single);
end

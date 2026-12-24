function C = constants()
%CONSTANTS  Model constants for the confinement-aware pressure-strain closure.
%
%   C = model.constants() returns a struct of all model constants in one
%   place. Nothing else in the repository is allowed to hard-code a constant.
%
%   Provenance of every value is stated. Values marked CALIBRATE are the
%   free parameters of this work and are the target of +calib.
%
%   See also model.phi_blocking, model.phi_SSG, model.phi_LRR

% ---- Base RSM constants -------------------------------------------------
C.LRR.C1      = 1.8;      % Rotta (slow)         [Launder, Reece & Rodi 1975]
C.LRR.C2      = 0.6;      % IP (rapid)           [Launder, Reece & Rodi 1975]

C.SSG.C1      = 3.4;      % [Speziale, Sarkar & Gatski 1991, JFM 227:245-272]
C.SSG.C1s     = 1.8;
C.SSG.C2      = 4.2;
C.SSG.C3      = 0.8;
C.SSG.C3s     = 1.3;
C.SSG.C4      = 1.25;
C.SSG.C5      = 0.4;

% ---- Dissipation-rate equation -----------------------------------------
C.eps.Ce1     = 1.44;
C.eps.Ce2     = 1.83;     % EB-RSM value [Manceau 2015, IJHFF 51:195-220]
C.eps.sigma   = 1.0;
C.eps.Cmu     = 0.22;     % Daly-Harlow diffusion coefficient
C.eps.Ct      = 6.0;      % Kolmogorov time-scale bound
% CL and Ceta are the EB-RSM values [Manceau 2015, IJHFF 51:195-220, Eq. C.13],
% verified against src/TurbulenceModels/.../RAS/EBRSM/EBRSM.C in OpenFOAM
% v2306, which ships Cl = 0.133 and Ceta = 80.
%
% They previously read 0.164 and 75, which are the Durbin v2-f
% elliptic-RELAXATION values, not the elliptic-BLENDING ones. That made the
% length scale about a quarter too large, so alpha rose far too slowly: on the
% Re_tau = 1000 duct it reached only 0.43 at y+ = 31 where EB-RSM gives 0.84.
% Since the homogeneous pressure-strain carries weight alpha^3, it was being
% applied at 0.077 of its strength instead of 0.59, the wall-normal stress was
% starved, and the turbulence decayed away. Correcting them is not calibration:
% the model's justification is that it reduces to published EB-RSM at a single
% wall, which it cannot do while carrying another model's length scale.
C.eps.CL      = 0.133;    % length-scale coefficient (elliptic blending)
C.eps.Ceta    = 80.0;     % Kolmogorov length-scale coefficient

% ---- Thermal closure ----------------------------------------------------
C.thermal.cTheta = 0.22;  % GGDH coefficient [Daly & Harlow 1970]
C.thermal.Prt    = 0.85;  % SGDH baseline (constant-Prt reference)
C.thermal.R      = 0.5;   % thermal-to-mechanical time-scale ratio (SGDH-level)

% ---- Confinement-aware blocking term: THE NEW PARAMETERS ---------------
% CALIBRATE. Initial guesses only. See +calib/run_calibration.m and
% +symderiv/derive_lambda.m for how these are constrained.
C.blocking.CB    = 5.0;   % overall amplitude of phi_ij,B
                          % NOTE: 5.0 is the EB-RSM near-wall coefficient and
                          % is used ONLY as a starting point, not as a claim.
C.blocking.p     = 2.0;   % composition exponent of the generalised mean that
                          % combines per-wall blocking measures.
                          % p = 1 is naive linear superposition.
                          % symderiv.solve_p_from_anchors returns p = 0.8585
                          % from the two RDT anchors below. The default is
                          % LEFT AT 2.0 ON PURPOSE so that
                          % symderiv.check_corner_limit fails out of the box
                          % and forces you to do WP1 rather than inherit a
                          % number you have not checked.
C.blocking.nExp  = 3.0;   % exponent in the blocking measure lam = 1 - alpha^n.
                          % n = 3 is NOT free: it is the exponent EB-RSM uses
                          % on its blending function, verified directly against
                          % src/TurbulenceModels/.../RAS/EBRSM in OpenFOAM
                          % v2306, where Phi = (1-f^3) Phi^W + f^3 Phi^H.
                          % [Manceau 2015, IJHFF 51:195-220]
                          % With this value the closure reduces EXACTLY to
                          % published EB-RSM at a single wall, and differs only
                          % through the multi-wall composition in
                          % model.lambda_confinement. Changing it breaks that
                          % reduction, so it should not be calibrated.
                          %
                          % CORRECTION: this was previously used as
                          % lam = (1-alpha)^n, which the same citation does not
                          % support. See model/blocking_measure.m for the
                          % measured consequence.
C.blocking.alphaFloor = 1e-8;

% ---- Analytical anchors -------------------------------------------------
% THERE IS EXACTLY ONE CONFIRMED ANCHOR: the corner value below.
%
% A2 = 2.121  CONFIRMED. Nagata, Hunt, Sakai & Suzuki, J. Fluid Mech.
% 646:499-526, from the abstract verbatim: "the mean square velocity
% fluctuation ... in the corner is u1^2(X,0,0) = 2.121 u_inf1^2, independent of
% the form of the spectrum". The spectrum-independence is what makes it usable
% as an anchor at all.
% (Citation YEAR is unresolved: this repo has carried 2010, which matches JFM
% vol. 646; the confirming read was reported as 2011. A human must settle it.)
C.anchor.cornerAmplification = 2.121;
C.anchor.cornerTol           = 0.02;   % tolerance used by the unit test

% A1: single-wall amplification of the wall-parallel variance at the surface.
%
% NOW DERIVED, no longer a guess. symderiv.derive_A1_blocking carries out the
% Hunt & Graham (1978) surface-blocking calculation symbolically and returns
%
%       A1 = 3/2   EXACTLY,
%
% for BOTH wall-parallel components, with <u2^2> = 0 at the wall. The
% derivation never specialises E(k): only int E dk appears and it cancels in
% the ratio, so the result is spectrum-independent - the same property Nagata
% et al. report for the corner constant, which is a consistency check on the
% method rather than an assumption fed into it.
%
% Consequence: A2/A1 = 2.121/1.5 = 1.41400 against sqrt(2) = 1.41421, i.e. the
% suspected sqrt(2) relation holds to four figures. The residual is that the
% published 2.121 is a rounded 3/sqrt(2) = 2.12132.
%
% STILL NOT DERIVED, AND MUST NOT BE CLAIMED AS SUCH: the COMPOSITION rule.
% The power mean with exponent p is a modelling choice fitted to carry A1 into
% A2; nothing above derives that a power mean is the right interpolant. WP1 is
% therefore advanced, not closed.
%
% singleWallVerified STAYS false. targets.json G1 lists "set
% singleWallVerified by fiat" as forbidden remediation and reserves the flag
% for a human. A derivation by this code is evidence for that human to weigh,
% not a substitute for the decision.
C.anchor.singleWallAmplification = 1.5;   % = 3/2, derived; see derive_A1_blocking
C.anchor.singleWallVerified      = false; % <-- only a human may set this

% ---- Numerics -----------------------------------------------------------
C.num.tiny    = 1e-30;
C.num.realizabilityTol = 1e-10;
end

function lam = blocking_measure(alpha, C)
%BLOCKING_MEASURE  Per-wall blocking measure from the blending scalar.
%
%   lam = model.blocking_measure(alpha) maps the elliptic-blending scalar
%   alpha (0 at the wall, -> 1 far from it) onto a blocking measure that is
%   1 at the wall and 0 in the free region:
%
%       lam = 1 - alpha^n
%
%   PROVENANCE, AND A CORRECTION.
%   This previously read lam = (1 - alpha)^n, with a comment citing the
%   exponent used on the blending function in EB-RSM
%   [Manceau 2015, IJHFF 51:195-220]. That citation does not support that
%   formula. The EB-RSM implementation (verified directly against
%   src/TurbulenceModels/turbulenceModels/RAS/EBRSM in OpenFOAM v2306) blends
%   with
%       Phi = (1 - f^3) Phi^W + f^3 Phi^H
%   i.e. the weight on the near-wall term is (1 - alpha^3), NOT (1 - alpha)^3.
%   The two differ enormously away from the wall:
%
%       alpha        0.5      0.8      0.9
%       1 - alpha^3  0.875    0.488    0.271
%       (1-alpha)^3  0.125    0.008    0.001
%       ratio          7x      61x     271x
%
%   With the old form the blocking term was switched off everywhere except a
%   sliver at the wall, which is why the confinement parameter Lambda had no
%   measurable leverage on the solution. The dissipation tensor in the same
%   solvers already used the correct (1 - alpha^3) form, so the model was
%   internally inconsistent.
%
%   With lam = 1 - alpha^n and n = 3 this reproduces the EB-RSM weight
%   exactly, so the closure reduces to published EB-RSM at a single wall and
%   departs from it only through the multi-wall composition in
%   model.lambda_confinement - which is the actual claim of this work.
%
%   INPUT   alpha : [N x W] blending scalar per wall (or per direction)
%   OUTPUT  lam   : same size, clipped to [0,1]

if nargin < 2, C = model.constants(); end
validateattributes(alpha, {'numeric'}, {'2d','real','finite'});

a   = min(max(alpha, 0), 1);
lam = 1 - a.^C.blocking.nExp;
lam = min(max(lam, 0), 1);
end

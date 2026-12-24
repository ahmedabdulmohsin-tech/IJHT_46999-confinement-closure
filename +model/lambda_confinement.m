function [Lambda, info] = lambda_confinement(lam_w, C)
%LAMBDA_CONFINEMENT  Geometric confinement parameter from per-wall blocking.
%
%   Lambda = model.lambda_confinement(lam_w) combines the per-wall blocking
%   measures lam_w (one column per contributing wall) into a single scalar
%   confinement parameter using a generalised (power) mean:
%
%       Lambda = ( sum_w lam_w^p )^(1/p)
%
%   THE POINT OF THIS FUNCTION IS THE EXPONENT p.
%   p = 1 is linear superposition of wall effects - the naive choice. The
%   literature gives a specific reason to doubt it. Nagata, Hunt, Sakai &
%   Suzuki (2010) report a two-wall corner amplification of 2.121; with the
%   (unverified) single-wall value 3/2 the EXCESS amplification in the corner
%   is 2.24 times the single-wall excess, i.e. ~12% MORE than superposition.
%   p < 1 encodes that. See symderiv.solve_p_from_anchors, and note that
%   symderiv.check_corner_limit deliberately FAILS on the default p = 2 - it
%   is a gate, not a formality.
%
%   INPUT
%     lam_w : [N x W] per-wall blocking measures in [0,1], W = number of walls
%     C     : (optional) constants struct
%
%   OUTPUT
%     Lambda : [N x 1] in [0, W^(1/p)]
%     info   : struct with the exponent used and the per-wall contributions
%
%   NOTE: Lambda is NOT normalised to [0,1] on purpose. Its magnitude in the
%   corner relative to a single wall is the physically meaningful output and
%   normalising would destroy exactly the information being modelled.

if nargin < 2, C = model.constants(); end
validateattributes(lam_w, {'numeric'}, {'2d','real','nonnegative','finite'});

p = C.blocking.p;
assert(p > 0, 'model:lambda:badExponent', 'Composition exponent p must be > 0.');

Lambda = sum(lam_w.^p, 2).^(1/p);

if nargout > 1
    info.p             = p;
    info.nWalls        = size(lam_w, 2);
    info.perWall       = lam_w;
    info.maxPossible   = size(lam_w,2)^(1/p);
    info.superadditive = p < 1;   % p < 1 => corner exceeds linear superposition
end
end

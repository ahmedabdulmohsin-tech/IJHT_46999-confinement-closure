function p = solve_p_from_anchors(A1, A2, C)
%SOLVE_P_FROM_ANCHORS  Composition exponent implied by the two RDT anchors.
%
%   Requiring  1 + (A1-1) * 2^(1/p) = A2  gives
%
%       p = ln 2 / ln[ (A2-1)/(A1-1) ]
%
%   With the (unverified) A1 = 3/2 and the published A2 = 2.121 this returns
%   p ~= 0.858, i.e. NOT the p = 2 currently sitting in model.constants and
%   NOT the naive p = 1. Treat that as a finding to be tested, not accepted.

if nargin < 3, C = model.constants(); end
if nargin < 1 || isempty(A1), A1 = C.anchor.singleWallAmplification; end
if nargin < 2 || isempty(A2), A2 = C.anchor.cornerAmplification;     end

r = (A2 - 1)/(A1 - 1);
assert(r > 1, 'symderiv:badAnchors', ...
    'Corner excess must exceed single-wall excess; got ratio %.4f.', r);
p = log(2)/log(r);
fprintf('solve_p_from_anchors: A1=%.4f A2=%.4f ratio=%.4f -> p=%.4f\n', A1, A2, r, p);
end

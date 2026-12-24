function [Rp, nFixed] = realizability_project(R, tiny)
%REALIZABILITY_PROJECT  Project R_ij onto the realizable cone.
%
%   Enforces Schumann's conditions by eigen-decomposition and clipping of
%   negative eigenvalues. MATLAB has no built-in for this; it must be applied
%   after every closure update, otherwise a badly conditioned blocking term
%   can drive a normal stress negative and the solver will diverge silently.
%
%   OUTPUT nFixed : number of points that required clipping (report it -
%                   a model that constantly needs clipping is a broken model)
%
%   WHY THERE IS A PRE-SCREEN.
%   This used to run eig() at every point, so a 65536-point field cost 65536
%   eigen-decompositions per call. That was unaffordable per sweep, so callers
%   invoked it only every realizEvery sweeps - and that is what stopped the
%   fixed-point iterations converging. A projection applied periodically is not
%   part of the iteration map: between firings the update pushes the state off
%   the constraint, the projection snaps it back, and the two never agree. It
%   was measurable. In the a priori duct solve, 1% of the points carried 90% of
%   the global residual, every one of them with successive updates pointing in
%   opposite directions (median cos = -0.65), and the residual plateaued at
%   8.1e-5 for ever. Removing the periodic projection let it decay again.
%
%   The fix is to make the projection cheap enough to apply every sweep. A
%   symmetric 3x3 matrix is positive semi-definite if and only if all seven of
%   its principal minors are non-negative: the three diagonal entries, the
%   three 2x2 principal minors, and the determinant. Those are pure arithmetic
%   and vectorise. Points that pass have no negative eigenvalue, so eig() would
%   have changed nothing there; only the points that fail need it. In practice
%   that is a small fraction of the field, so the cost falls by two orders of
%   magnitude and the answer is identical.

if nargin < 2, C = model.constants(); tiny = C.num.tiny; end
validateattributes(R, {'numeric'}, {'2d','ncols',6,'real'});

R11 = R(:,1); R22 = R(:,2); R33 = R(:,3);
R12 = R(:,4); R13 = R(:,5); R23 = R(:,6);

% 1x1 principal minors
psd =  R11 >= 0 & R22 >= 0 & R33 >= 0;
% 2x2 principal minors
psd = psd & (R11.*R22 - R12.^2) >= 0 ...
          & (R11.*R33 - R13.^2) >= 0 ...
          & (R22.*R33 - R23.^2) >= 0;
% determinant
detR = R11.*(R22.*R33 - R23.^2) ...
     - R12.*(R12.*R33 - R23.*R13) ...
     + R13.*(R12.*R23 - R22.*R13);
psd = psd & detR >= 0;

Rp   = R;
idx  = find(~psd);
nFixed = 0;
if isempty(idx), return; end

Rf = util.voigt2full(R(idx,:));
for q = 1:numel(idx)
    A = 0.5*(Rf(:,:,q) + Rf(:,:,q).');
    [V, D] = eig(A);
    d = diag(D);
    if any(d < -tiny)
        d(d < 0) = 0;
        Rf(:,:,q) = V*diag(d)*V.';
        nFixed = nFixed + 1;
    end
end
Rp(idx,:) = util.full2voigt(Rf);
end

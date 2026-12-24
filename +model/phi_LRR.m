function phi = phi_LRR(R, eps, k, S, Om, C)
%PHI_LRR  Homogeneous LRR-IP pressure-strain model.
%   [Launder, Reece & Rodi 1975, J. Fluid Mech. 68:537-566]
%
%   phi_ij = -C1 (eps/k)(R_ij - 2/3 k d_ij) - C2 (P_ij - 2/3 P d_ij)
%
%   INPUT  R [Nx6] Voigt, eps [Nx1], k [Nx1],
%          S [Nx6] mean strain rate, Om [Nx3] mean rotation (w12,w13,w23)
%   OUTPUT phi [Nx6] traceless

if nargin < 6, C = model.constants(); end
tiny = C.num.tiny;
[P, Pk] = model.production(R, S, Om);

phi = zeros(size(R));
dv  = [1 1 1 0 0 0];
for m = 1:6
    slow  = -C.LRR.C1 .* (eps./max(k,tiny)) .* ( R(:,m) - (2/3).*k.*dv(m) );
    rapid = -C.LRR.C2 .* ( P(:,m) - (2/3).*Pk.*dv(m) );
    phi(:,m) = slow + rapid;
end
end

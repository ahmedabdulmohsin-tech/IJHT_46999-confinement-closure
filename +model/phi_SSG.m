function phi = phi_SSG(R, eps, k, S, Om, C)
%PHI_SSG  Homogeneous SSG pressure-strain model (quasi-linear).
%   [Speziale, Sarkar & Gatski 1991, J. Fluid Mech. 227:245-272]
%
%   phi_ij = -(C1 eps + C1s P) b_ij
%            + C2 eps (b_ik b_kj - 1/3 b_mn b_mn d_ij)
%            + (C3 - C3s sqrt(II_b)) k S_ij
%            + C4 k (b_ik S_jk + b_jk S_ik - 2/3 b_mn S_mn d_ij)
%            + C5 k (b_ik W_jk + b_jk W_ik)
%
%   Sign convention for W follows Pope (2000): W_ij = 0.5(dU_i/dx_j - dU_j/dx_i).
%
%   Vectorised with pagemtimes (R2020b+); the per-node loop it replaces was a
%   dominant cost of the 2-D duct solver. The arithmetic is unchanged and was
%   verified against the loop version to machine precision on random
%   realizable states.

if nargin < 6, C = model.constants(); end
N = size(R,1);
[~, Pk] = model.production(R, S, Om);

b  = model.anisotropy(R, k);            % [N x 6]
Bf = util.voigt2full(b);                % [3 x 3 x N]
Sf = util.voigt2full(S);
Wf = util.omega2full(Om);

IIb = sum(b(:,1:3).^2, 2) + 2*sum(b(:,4:6).^2, 2);   % b_mn b_mn

% reshape the per-node scalars to page vectors
p3 = @(v) reshape(v, 1, 1, N);
I3 = eye(3);

BB = pagemtimes(Bf, Bf);
BS = pagemtimes(Bf, Sf);
SB = pagemtimes(Sf, Bf);
BW = pagemtimes(Bf, pagetranspose(Wf));
WB = pagemtimes(Wf, Bf);

% trace(b*b) = b_mn b_nm = b_mn b_mn = IIb since b is symmetric.
% trace(b*S) = b_mn S_nm = b_mn S_mn likewise.
trBS = sum(b(:,1:3).*S(:,1:3), 2) + 2*sum(b(:,4:6).*S(:,4:6), 2);

t1 = -( p3(C.SSG.C1*eps + C.SSG.C1s*Pk) ) .* Bf;
t2 =  p3(C.SSG.C2*eps) .* ( BB - (1/3)*p3(IIb).*I3 );
t3 =  p3( (C.SSG.C3 - C.SSG.C3s*sqrt(max(IIb,0))) .* k ) .* Sf;
t4 =  p3(C.SSG.C4*k) .* ( BS + SB - (2/3)*p3(trBS).*I3 );
t5 =  p3(C.SSG.C5*k) .* ( BW + WB );

phi = util.full2voigt(t1 + t2 + t3 + t4 + t5);
phi = phi - (1/3)*sum(phi(:,1:3),2)*[1 1 1 0 0 0];   % enforce tracelessness
end

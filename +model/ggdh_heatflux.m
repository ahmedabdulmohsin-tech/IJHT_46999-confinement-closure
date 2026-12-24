function [uth, alpha_t] = ggdh_heatflux(R, k, eps, gradT, C)
%GGDH_HEATFLUX  Generalised Gradient Diffusion Hypothesis for the heat flux.
%   [Daly & Harlow 1970, Phys. Fluids 13:2634-2649]
%
%       -<u_i' theta'> = c_theta (k/eps) R_ij dT/dx_j
%
%   INPUT  R [Nx6] Voigt, k [Nx1], eps [Nx1], gradT [Nx3]
%   OUTPUT uth     [Nx3] turbulent heat flux <u_i' theta'>
%          alpha_t [Nx1] equivalent isotropic diffusivity, for diagnostics
%                  and for computing Pr_t = nu_t / alpha_t (Figure F9)
%
%   CAVEAT, and it matters for this paper: Angelino et al. (2019, IJHMT 138)
%   show GGDH alone -- even coupled to EB-RSM -- underpredicts strongly
%   three-dimensional heat transfer, and that elliptic-blending GGDH is
%   needed to recover LES/experiment. Ablation A4 exists precisely to find
%   out whether the residual error in this work is dynamic or thermal.

if nargin < 5, C = model.constants(); end
N = size(R,1);
validateattributes(gradT, {'numeric'}, {'2d','nrows',N,'ncols',3});

tiny = C.num.tiny;
tau  = k ./ max(eps, tiny);
idx  = [1 4 5; 4 2 6; 5 6 3];

uth = zeros(N,3);
for a = 1:3
    acc = zeros(N,1);
    for b = 1:3
        acc = acc + R(:,idx(a,b)) .* gradT(:,b);
    end
    uth(:,a) = -C.thermal.cTheta .* tau .* acc;
end

if nargout > 1
    gmag2   = sum(gradT.^2, 2);
    alpha_t = -sum(uth .* gradT, 2) ./ max(gmag2, tiny);
end
end

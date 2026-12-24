function [uth, alpha_t] = sgdh_heatflux(k, eps, nu_t, gradT, C)
%SGDH_HEATFLUX  Simple gradient diffusion with constant turbulent Prandtl no.
%   Baseline for ablation A4. -<u_i' theta'> = (nu_t/Pr_t) dT/dx_i
if nargin < 5, C = model.constants(); end
alpha_t = nu_t ./ C.thermal.Prt;
uth     = -alpha_t .* gradT;
end

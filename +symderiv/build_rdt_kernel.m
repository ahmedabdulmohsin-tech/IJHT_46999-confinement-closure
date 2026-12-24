function K = build_rdt_kernel(opts)
%BUILD_RDT_KERNEL  Symbolic Hunt-Graham blocking kernel for a rigid surface.
%
%   K = symderiv.build_rdt_kernel() returns a struct of symbolic objects
%   describing the linear (rapid-distortion) blocking of homogeneous
%   isotropic turbulence by a plane rigid surface.
%
%   BASIS
%     Hunt, J.C.R. & Graham, J.M.R. (1978) "Free-stream turbulence near plane
%     boundaries", J. Fluid Mech. 84:209-235.
%
%   The impermeability condition u_n = 0 at the surface is satisfied by
%   superposing an irrotational correction on the incident field. In wavenumber
%   space this produces an exponential attenuation exp(-k_h * y) of the
%   correction, k_h being the wavenumber magnitude parallel to the surface.
%
%   WHAT YOU MUST SUPPLY
%     The 3-D energy spectrum E(k). The classical result is that the SURFACE
%     values of the variances are INDEPENDENT of the spectrum shape - this is
%     stated explicitly by Nagata et al. (2010) for the corner constant 2.121.
%     Use that independence as a correctness check: derive with a von Karman
%     spectrum and with a delta-function spectrum and confirm the surface
%     values agree.
%
%   OUTPUT K
%     .k, .kh, .y     symbolic wavenumber / wall distance
%     .E              symbolic spectrum
%     .Phi_iso        isotropic spectrum tensor Phi_ij(k)
%     .attn           blocking attenuation factor exp(-kh*y)
%     .assumptions    text record of every assumption made

if nargin < 1, opts = struct(); end
if ~isfield(opts,'spectrum'), opts.spectrum = 'vonKarman'; end

syms k k1 k2 k3 kh y L real
assume(k  > 0);  assume(kh > 0);  assume(y >= 0);  assume(L > 0);

switch lower(opts.spectrum)
    case 'vonkarman'
        syms a real; assume(a > 0);
        E = a * (k*L)^4 / (1 + (k*L)^2)^(17/6) / k;
    case 'delta'
        % single-scale spectrum; used to verify spectrum-independence
        syms k0 real; assume(k0 > 0);
        E = dirac(k - k0);
    otherwise
        error('symderiv:badSpectrum','Unknown spectrum "%s".', opts.spectrum);
end

% Isotropic spectrum tensor: Phi_ij = E/(4 pi k^2) (d_ij - k_i k_j / k^2)
kv  = [k1; k2; k3];
Phi = (E/(4*sym(pi)*k^2)) * (eye(3) - (kv*kv.')/k^2);

K = struct();
K.k = k; K.k1 = k1; K.k2 = k2; K.k3 = k3; K.kh = kh; K.y = y; K.L = L;
K.E = E;  K.Phi_iso = Phi;
K.attn = exp(-kh*y);
K.assumptions = { ...
    'Linear RDT: nonlinear terms neglected (short time, t << L/u).'; ...
    'Inviscid outside a thin viscous layer (Hunt & Graham 1978).'; ...
    'Incident turbulence homogeneous and isotropic.'; ...
    'Surface is plane, rigid, impermeable, of infinite extent.'; ...
    'Mean shear absent. EXTENDING THIS TO SHEARED FLOW IS THE OPEN STEP.'};
end

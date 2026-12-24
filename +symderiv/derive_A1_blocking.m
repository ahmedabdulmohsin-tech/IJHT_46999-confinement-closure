function out = derive_A1_blocking(verbose)
%DERIVE_A1_BLOCKING  Derive the single-wall surface amplification A1 from RDT.
%
%   out = symderiv.derive_A1_blocking()
%
%   WHAT THIS SETTLES.
%   A1, the Hunt & Graham (1978) amplification of the WALL-PARALLEL variance at
%   a rigid surface, has been carried in this repository as an UNVERIFIED GUESS
%   of 3/2, justified only by the arithmetic coincidence 3/sqrt(2) = 2.12132
%   against the confirmed corner value 2.121. Everything downstream - the
%   composition exponent p, Lambda, and every constant calibrated through them
%   - inherited that status. This function derives A1 instead.
%
%   THE DERIVATION.
%   Homogeneous isotropic turbulence occupies y > 0 above a rigid plane at
%   y = 0. Impermeability requires u_2 = 0 on the wall. Following Hunt & Graham,
%   satisfy it by adding an IRROTATIONAL correction u^S = grad(phi) with
%   lap(phi) = 0, decaying away from the wall. For one Fourier mode with
%   horizontal wavenumber k_h = sqrt(k1^2 + k3^2),
%
%       phi = A exp(i(k1 x1 + k3 x3)) exp(-k_h y),
%       u^S = ( i k1 A,  -k_h A,  i k3 A ) exp(-k_h y).
%
%   Cancelling the incident normal velocity at y = 0 fixes A = u2H/k_h, so AT
%   THE SURFACE
%
%       u1 = u1H + i (k1/k_h) u2H ,   u2 = 0 ,   u3 = u3H + i (k3/k_h) u2H.
%
%   The cross term contributes nothing to the variance: for isotropic
%   turbulence Phi_12 is real, so Re[i Phi_12] = 0. Hence
%
%       <u1^2>_wall = int [ Phi_11 + (k1^2/k_h^2) Phi_22 ] d3k .
%
%   Both integrals are evaluated below over the sphere of directions. Only
%   int E(k) dk survives, and it cancels in the ratio - which is WHY the result
%   is spectrum-independent, the same property Nagata et al. report for the
%   corner constant. E(k) is never specialised here, so that independence is a
%   result of the calculation rather than an assumption.
%
%   OUTPUT
%     .A1            derived amplification (symbolic, exact)
%     .A1_double     the same as a double
%     .I_incident    <u1^2> from the incident field, in units of int E dk
%     .I_blocking    the extra piece from the blocking correction
%     .A2_corner     the CONFIRMED literature corner value (not derived here)
%     .p             composition exponent implied by the derived A1
%     .sqrt2_ratio   A2/A1, to test the suspected sqrt(2) relation
%     .spectrumFree  true when no property of E(k) was used

if nargin < 1, verbose = true; end

syms th ph real
assume(th > 0 & th < sym(pi));
assume(ph > 0 & ph < 2*sym(pi));

% Direction cosines of the wavevector, with x2 the WALL-NORMAL axis.
e1 = sin(th)*cos(ph);
e2 = cos(th);
e3 = sin(th)*sin(ph);

% Isotropic spectrum tensor is (E/(4 pi k^2)) (delta_ij - e_i e_j). Integrating
% over d3k = k^2 sin(th) dk dth dph turns every component integral into
%     (int E dk) * (1/(4 pi)) * int (...) sin(th) dth dph,
% so int E dk factors out of everything and never has to be specified.
w = sin(th)/(4*sym(pi));
sphere = @(f) int(int(f*w, ph, 0, 2*sym(pi)), th, 0, sym(pi));

% Incident streamwise variance.
I_inc = sphere(1 - e1^2);

% Extra piece from the blocking correction: (k1^2/k_h^2) Phi_22, with
% k_h^2/k^2 = e1^2 + e3^2 = sin(th)^2 and Phi_22 ~ (1 - e2^2) = sin(th)^2.
I_blk = sphere( (e1^2/(e1^2 + e3^2)) * (1 - e2^2) );

I_inc = simplify(I_inc);
I_blk = simplify(I_blk);

% A1 is the ratio of the surface variance to the incident one. Both carry the
% same factor int E dk, which is exactly why it cancels.
A1 = simplify((I_inc + I_blk)/I_inc);

% Wall-normal component at the surface: must vanish identically.
I_normal_wall = sym(0);          % u2 = u2H + u2S = 0 by construction

% Spanwise component, by the same construction with k3 in place of k1.
I_blk3 = simplify(sphere( (e3^2/(e1^2 + e3^2)) * (1 - e2^2) ));
A3 = simplify((sphere(1 - e3^2) + I_blk3)/sphere(1 - e3^2));

C  = model.constants();
A2 = sym(C.anchor.cornerAmplification);       % CONFIRMED literature value

out = struct();
out.A1          = A1;
out.A1_double   = double(A1);
out.A3          = A3;
out.I_incident  = I_inc;
out.I_blocking  = I_blk;
out.I_normal_wall = I_normal_wall;
out.A2_corner   = double(A2);
out.sqrt2_ratio = double(A2/A1);
out.p           = log(2)/log(double((A2-1)/(A1-1)));
out.spectrumFree = true;

if verbose
    fprintf('\n--- single-wall RDT blocking, surface values ---\n');
    fprintf('  incident  <u1^2>            : %s  (x int E dk)\n', char(I_inc));
    fprintf('  blocking extra             : %s  (x int E dk)\n', char(I_blk));
    fprintf('  A1 = <u1^2>_wall/<u1^2>_inf : %s = %.6f\n', char(A1), double(A1));
    fprintf('  A3 (spanwise, by symmetry)  : %s = %.6f\n', char(A3), double(A3));
    fprintf('  <u2^2> at the wall          : 0 (exactly, by construction)\n');
    fprintf('  E(k) never specialised      : spectrum-independent result\n');
    fprintf('\n--- against the confirmed corner anchor ---\n');
    fprintf('  A2 (Nagata et al., confirmed): %.4f\n', double(A2));
    fprintf('  A2/A1                        : %.6f   (sqrt(2) = %.6f)\n', ...
            out.sqrt2_ratio, sqrt(2));
    fprintf('  excess ratio (A2-1)/(A1-1)   : %.6f\n', double((A2-1)/(A1-1)));
    fprintf('  implied p = ln2/ln(excess)   : %.6f\n', out.p);
end
end

function out = derive_lambda(K, opts)
%DERIVE_LAMBDA  WP1: derive A1 from RDT blocking, and expose what is NOT derived.
%
%   out = symderiv.derive_lambda()
%   out = symderiv.derive_lambda(symderiv.build_rdt_kernel(), opts)
%
%   Every step below is printed so it can be checked by hand. Nothing is
%   asserted that is not computed here.
%
%   ====================== THE DERIVATION, STEP BY STEP ====================
%
%   S1. GEOMETRY. Homogeneous isotropic turbulence fills y > 0 above a rigid
%       plane at y = 0. Impermeability requires u_2 = 0 on the wall.
%
%   S2. BLOCKING CORRECTION (Hunt & Graham 1978). Add an IRROTATIONAL field
%       u^S = grad(phi), lap(phi) = 0, decaying away from the wall. For one
%       Fourier mode of horizontal wavenumber k_h = sqrt(k1^2 + k3^2),
%
%           phi  = A exp(i(k1 x1 + k3 x3)) exp(-k_h y)
%           u^S  = ( i k1 A, -k_h A, i k3 A ) exp(-k_h y)
%
%   S3. SURFACE CONDITION. u_2^S(0) = -u_2^H(0) gives A = u_2^H / k_h, hence
%       at the wall
%
%           u1 = u1H + i (k1/k_h) u2H,   u2 = 0,   u3 = u3H + i (k3/k_h) u3H
%
%   S4. THE CROSS TERM VANISHES. |u1|^2 carries 2 (k1/k_h) Re[i Phi_12], and
%       for isotropic turbulence without helicity Phi_12 is REAL, so
%       Re[i Phi_12] = 0. This is checked symbolically below, not assumed.
%
%   S5. THE INTEGRAL.
%           <u1^2>_wall = int [ Phi_11 + (k1^2/k_h^2) Phi_22 ] d3k
%       With Phi_ij = E(k)/(4 pi k^2) (delta_ij - e_i e_j) and d3k = k^2 dk dOm,
%       the k^2 cancels and the integral SEPARATES into
%           (int E dk) x (angular integral of a function of direction only).
%       AT y = 0 ONLY. That separation is the whole reason the surface value is
%       spectrum-independent, and it is why this function also evaluates the
%       full 3-D integral for two very different spectra as a check.
%
%   S6. WHAT IS *NOT* DERIVED. The COMPOSITION rule. The power mean with
%       exponent p is a modelling choice fitted to carry A1 into the confirmed
%       corner value A2; nothing here derives that a power mean is the right
%       interpolant between one wall and two. Lambda must not be called derived.
%
%   S7. SCOPE. This is the INVISCID source-region value. Hunt & Graham's full
%       solution has a viscous layer in which no-slip drives the tangential
%       components to zero AT the wall; 3/2 is the plateau just outside it, not
%       the literal wall value. There is also no mean shear anywhere here.
%   ========================================================================

if nargin < 1 || isempty(K), K = symderiv.build_rdt_kernel(); end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'verbose'), opts.verbose = true; end
if ~isfield(opts,'yProfile'), opts.yProfile = [0 0.05 0.2 0.5 1.0]; end
v = opts.verbose;

C = model.constants();

% ---------------------------------------------------------------- S4 -----
% Phi_12 real  =>  the cross term contributes nothing.
syms th ph real
assume(th > 0 & th < sym(pi));
assume(ph > 0 & ph < 2*sym(pi));
e1 = sin(th)*cos(ph);  e2 = cos(th);  e3 = sin(th)*sin(ph);
Phi12_ang = -e1*e2;                       % (delta_12 - e1 e2), delta_12 = 0
crossTermIsReal = isequal(imag(Phi12_ang), sym(0));

% ---------------------------------------------------------------- S5 -----
% Angular integrals, with weight sin(th)/(4 pi).
w      = sin(th)/(4*sym(pi));
sphere = @(f) simplify(int(int(f*w, ph, 0, 2*sym(pi)), th, 0, sym(pi)));

I_inc = sphere(1 - e1^2);                                  % expect 2/3
I_blk = sphere((e1^2/(e1^2 + e3^2)) * (1 - e2^2));         % expect 1/3
A1_ang = simplify((I_inc + I_blk)/I_inc);                  % expect 3/2

% ------------------------------------------- the decisive spectrum test ---
% Evaluate the FULL 3-D integral numerically for two very different spectra.
% If the surface value is genuinely spectrum-independent both must return 3/2.
spec = struct('name', {'vonKarman','delta'}, 'A1', {NaN,NaN}, 'prof', {[],[]});

% von Karman: E(k) = k^4 / (1 + k^2)^(17/6)   (L = 1, amplitude cancels)
Evk = @(k) k.^4 ./ (1 + k.^2).^(17/6);
% delta spectrum at k0 = 1: all energy at a single wavenumber
k0  = 1;

for s = 1:2
    if s == 1
        [A1n, prof] = local_numeric_A1(Evk, [], opts.yProfile);
    else
        [A1n, prof] = local_numeric_A1([], k0, opts.yProfile);
    end
    spec(s).A1 = A1n;  spec(s).prof = prof;
end

% ------------------------------------------------------------ anchors -----
A1_wall = A1_ang;                              % DERIVED, not assumed
A2_wall = sym(C.anchor.cornerAmplification);   % CONFIRMED literature value
ratio     = (A2_wall - 1)/(A1_wall - 1);
p_implied = log(sym(2))/log(ratio);

syms y1 y2 real
assume(y1 >= 0); assume(y2 >= 0);
n    = C.blocking.nExp;
lam1 = 1 - y1^n;   lam2 = 1 - y2^n;            % blocking_measure form
pp   = sym(C.blocking.p);
Lambda_sym = (lam1^pp + lam2^pp)^(1/pp);

out = struct();
out.I_incident     = I_inc;
out.I_blocking     = I_blk;
out.A1_wall        = A1_wall;
out.A1_double      = double(A1_wall);
out.crossTermReal  = crossTermIsReal;
out.spectra        = spec;
out.A2_wall        = A2_wall;
out.ratio          = simplify(ratio);
out.p_implied      = double(p_implied);
out.Lambda_sym     = simplify(Lambda_sym);
out.compositionDerived = false;   % <- the honest flag
out.notes = { ...
 'A1 = 3/2 is DERIVED here (S1-S5) and checked against two spectra.'; ...
 'A2 = 2.121 is a CONFIRMED literature value, not derived here.'; ...
 'The power-mean COMPOSITION is a modelling choice, NOT derived (S6).'; ...
 'Inviscid source-region value; no viscous layer, no mean shear (S7).'};

if v
    fprintf('\n=============== WP1: single-wall blocking (S1-S5) ===============\n');
    fprintf('S4  Phi_12 purely real  -> cross term drops : %d\n', crossTermIsReal);
    fprintf('S5  incident   angular integral             : %s\n', char(I_inc));
    fprintf('S5  blocking   angular integral             : %s\n', char(I_blk));
    fprintf('S5  A1 = (inc + blk)/inc                    : %s = %.10f\n', ...
            char(A1_wall), double(A1_wall));

    fprintf('\n--- decisive check: full 3-D integral, two spectra ---\n');
    fprintf('    %-12s %14s %14s\n','spectrum','A1(y=0)','A1 - 3/2');
    for s = 1:2
        fprintf('    %-12s %14.10f %14.2e\n', ...
                spec(s).name, spec(s).A1, spec(s).A1 - 1.5);
    end
    same = abs(spec(1).A1 - spec(2).A1) < 1e-6;
    fprintf('    spectra agree at the surface to 1e-6      : %d\n', same);
    if ~same
        fprintf(['    *** THEY DISAGREE. The surface value is spectrum-\n' ...
                 '        dependent and A1 is NOT settled. ***\n']);
    end

    fprintf('\n--- profile A1(y): where the spectrum-dependence actually lives ---\n');
    fprintf('    %-8s %14s %14s %12s\n','y/L','vonKarman','delta','difference');
    for i = 1:numel(opts.yProfile)
        d = spec(1).prof(i) - spec(2).prof(i);
        fprintf('    %-8.3g %14.6f %14.6f %12.2e\n', ...
                opts.yProfile(i), spec(1).prof(i), spec(2).prof(i), d);
    end
    dmax = max(abs(spec(1).prof(2:end) - spec(2).prof(2:end)));
    fprintf(['\n  CONCLUSION - SURFACE PLATEAU vs PROFILE. These are different\n' ...
             '  statements and only the first is spectrum-free:\n' ...
             '    * AT y = 0 the two spectra agree to %.1e. The attenuation\n' ...
             '      exp(-k_h y) -> 1 there, so the wavenumber and angular\n' ...
             '      integrals SEPARATE exactly, int E dk cancels in the ratio,\n' ...
             '      and A1 = 3/2 for ANY spectrum.\n' ...
             '    * FOR y > 0 they differ by up to %.2f. The attenuation couples\n' ...
             '      k to direction, the integrals no longer separate, and the\n' ...
             '      PROFILE is spectrum-dependent.\n' ...
             '  Hunt & Graham''s spectrum-dependence statement refers to the\n' ...
             '  PROFILE. It does not contradict the surface value derived here,\n' ...
             '  and this table is the evidence for that reading.\n'], ...
             abs(spec(1).A1 - spec(2).A1), dmax);
    fprintf(['  SCOPE: inviscid source-region value. No-slip drives the\n' ...
             '  tangential components to zero inside the viscous layer, so 3/2\n' ...
             '  is the plateau just outside it, not the literal wall value.\n' ...
             '  No mean shear anywhere in this derivation.\n']);

    fprintf('\n--- anchors and the composition exponent ---\n');
    fprintf('    A1 (derived)      : %.6f\n', double(A1_wall));
    fprintf('    A2 (literature)   : %.6f\n', double(A2_wall));
    fprintf('    A2/A1             : %.6f   (sqrt(2) = %.6f)\n', ...
            double(A2_wall/A1_wall), sqrt(2));
    fprintf('    excess ratio      : %.6f\n', double(out.ratio));
    fprintf('    p_implied         : %.6f   (constants.m has p = %g)\n', ...
            out.p_implied, C.blocking.p);
    fprintf('\n    COMPOSITION RULE DERIVED? %d  <-- power mean is a CHOICE\n', ...
            out.compositionDerived);
    fprintf('================================================================\n');
end
end

% =========================================================================
function [A1, prof] = local_numeric_A1(Efun, k0, yList)
%LOCAL_NUMERIC_A1  Full 3-D integral of the blocked surface variance.
%
%   Evaluates
%       <u1^2>(y) = int [ Phi_11 + attn^2 (k1^2/k_h^2) Phi_22
%                         - 2 attn (k1/k_h) Phi_12 ... ] d3k
%   but with the cross term dropped (S4: it is identically zero for isotropic
%   turbulence), and normalised by the incident <u1^2>. The attenuation
%   attn = exp(-k_h y) is what couples k to direction for y > 0 and therefore
%   what can make the PROFILE spectrum-dependent.
%
%   Efun : function handle E(k), or [] for a delta spectrum at k0.
%   k0   : location of the delta spectrum, or [] for a continuous E.
%
%   Gauss-Legendre in cos(th) and a midpoint rule in ph; the integrand is
%   smooth in both, so this converges quickly. The k integral is done by
%   quadrature for a continuous spectrum and collapses to one evaluation for
%   the delta spectrum - which is precisely the point of testing both.

nMu = 200;  nPh = 200;
[mu, wmu] = local_gauss(nMu);                 % mu = cos(th) on [-1,1]
ph  = (0.5:nPh-0.5)*(2*pi/nPh);   wph = (2*pi/nPh)*ones(size(ph));

MU  = mu(:);                 WMU = wmu(:);
PH  = ph(:).';               WPH = wph(:).';

sth = sqrt(max(1 - MU.^2, 0));
e1  = sth.*cos(PH);          % [nMu x nPh]
e2  = repmat(MU, 1, nPh);
e3  = sth.*sin(PH);
eh2 = e1.^2 + e3.^2;         % (k_h/k)^2 = sin^2(th)
eh  = sqrt(max(eh2, 0));

W2  = WMU*WPH;               % combined angular weight, integrates to 4 pi

Phi11 = 1 - e1.^2;           % x E(k)/(4 pi k^2), k^2 cancels with d3k
Phi22 = 1 - e2.^2;
blkAng = zeros(size(e1));
m = eh2 > 1e-14;
blkAng(m) = (e1(m).^2./eh2(m)).*Phi22(m);

prof = zeros(1, numel(yList));
for iy = 1:numel(yList)
    y = yList(iy);
    if isempty(Efun)
        % delta spectrum: one wavenumber, so int E dk -> E(k0) and the
        % k-dependence of attn is a single number.
        attn = exp(-eh*k0*y);
        num  = sum(sum((Phi11 + attn.^2 .* blkAng).*W2))/(4*pi);
        den  = sum(sum(Phi11.*W2))/(4*pi);
    else
        % continuous spectrum: integrate over k as well.
        kq = local_kgrid();
        Ek = Efun(kq);
        num = 0;  den = 0;
        for ik = 1:numel(kq)-1
            dk = kq(ik+1) - kq(ik);
            Em = 0.5*(Ek(ik) + Ek(ik+1));
            km = 0.5*(kq(ik) + kq(ik+1));
            attn = exp(-eh*km*y);
            num = num + Em*dk*sum(sum((Phi11 + attn.^2 .* blkAng).*W2))/(4*pi);
            den = den + Em*dk*sum(sum(Phi11.*W2))/(4*pi);
        end
    end
    prof(iy) = num/den;
end
A1 = prof(1);      % y = 0 must be first in yList
end

function kq = local_kgrid()
kq = logspace(-3, 3, 600);
end

function [x, w] = local_gauss(n)
%LOCAL_GAUSS  Gauss-Legendre nodes/weights on [-1,1] (Golub-Welsch).
i  = 1:n-1;
b  = i./sqrt(4*i.^2 - 1);
Jm = diag(b,1) + diag(b,-1);
[V, Dg] = eig(Jm);
[x, ix] = sort(diag(Dg));
w = 2*(V(1,ix).^2).';
x = x(:);  w = w(:);
end

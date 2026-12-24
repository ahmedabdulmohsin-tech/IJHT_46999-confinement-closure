function out = gci(h, phi, opts)
%GCI  Roache grid-convergence index for three systematically refined meshes.
%
%   out = validation.gci(h, phi)
%
%   h    [3x1] representative cell sizes, FINE to COARSE (h1 < h2 < h3)
%   phi  [3x1] the solution value on each of those meshes, same order
%
%   Follows Roache (1994, 1997) and the ASME V&V-20 / Celik et al. (2008)
%   procedure:
%
%       r21 = h2/h1 ,  r32 = h3/h2
%       e21 = phi2 - phi1 ,  e32 = phi3 - phi2
%       p   = |ln|e32/e21| + q(p)| / ln(r21)          solved by fixed point
%       q(p)= ln( (r21^p - s) / (r32^p - s) ) ,  s = sign(e32/e21)
%       phi_ext = (r21^p phi1 - phi2) / (r21^p - 1)
%       GCI_fine = Fs |(phi1-phi2)/phi1| / (r21^p - 1),  Fs = 1.25
%
%   WHAT THE OUTPUT MEANS, AND ITS LIMITS.
%   The GCI is a numerical-uncertainty band, not an accuracy claim: it says how
%   far the fine-grid answer may still move under further refinement, and says
%   nothing about the model. Two conditions must hold before it means anything
%   and BOTH are reported rather than assumed:
%     - monotonic convergence, i.e. e32/e21 > 0. If the ratio is negative the
%       solutions oscillate with refinement, no observed order exists, and the
%       extrapolation is meaningless.
%     - an observed order p near the scheme's formal order. A p far above it
%       usually means the meshes are not yet in the asymptotic range, and the
%       band is then optimistic.
%   out.asymptotic is true only when both hold.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'Fs'),      opts.Fs = 1.25;   end   % Roache's safety factor
if ~isfield(opts,'pFormal'), opts.pFormal = 2; end   % second-order schemes here
if ~isfield(opts,'pTol'),    opts.pTol = 1.0;  end

h   = h(:);  phi = phi(:);
validateattributes(h,   {'numeric'}, {'numel',3,'positive','increasing'});
validateattributes(phi, {'numeric'}, {'numel',3,'real','finite'});

r21 = h(2)/h(1);
r32 = h(3)/h(2);
assert(r21 > 1.05 && r32 > 1.05, 'validation:gciRatio', ...
    ['Refinement ratios %.3f and %.3f are too close to 1. Roache recommends ' ...
     'r >= 1.3; below that the differences are swamped by round-off and the ' ...
     'observed order is not recoverable.'], r21, r32);

e21 = phi(2) - phi(1);
e32 = phi(3) - phi(2);
ratio = e32/e21;

out.r21 = r21;  out.r32 = r32;
out.e21 = e21;  out.e32 = e32;
out.ratio = ratio;
out.monotonic = ratio > 0;

if ~out.monotonic
    % Oscillatory convergence: no observed order exists. Report it plainly
    % rather than returning a number that looks like an uncertainty.
    % EVERY field the monotonic branch defines is set here too, as NaN - a
    % caller that prints out.extrapErr must not error out on the one case the
    % study most needs reported.
    out.p = NaN;  out.phi_ext = NaN;  out.gci21 = NaN;  out.gci32 = NaN;
    out.ea21 = NaN;  out.extrapErr = NaN;  out.gciConsistency = NaN;
    out.asymptotic = false;
    out.note = sprintf(['OSCILLATORY: e32/e21 = %.3f < 0. The solution does ' ...
        'not converge monotonically with refinement, so no observed order ' ...
        'and no GCI can be defined.'], ratio);
    return
end

% Fixed-point solve for p (Celik et al. 2008 Eq. 3).
s = sign(ratio);
p = opts.pFormal;
for it = 1:200
    q  = log((r21^p - s)/(r32^p - s));
    pn = abs(log(abs(ratio)) + q)/log(r21);
    if abs(pn - p) < 1e-12, p = pn; break; end
    p = pn;
end

phi_ext = (r21^p * phi(1) - phi(2))/(r21^p - 1);
ea21    = abs((phi(1) - phi(2))/phi(1));
gci21   = opts.Fs * ea21 / (r21^p - 1);
ea32    = abs((phi(2) - phi(3))/phi(2));
gci32   = opts.Fs * ea32 / (r32^p - 1);

out.p        = p;
out.phi_ext  = phi_ext;
out.gci21    = gci21;          % fine-grid band, as a fraction
out.gci32    = gci32;
out.ea21     = ea21;
out.extrapErr = abs((phi_ext - phi(1))/phi_ext);
% Asymptotic range: consistent GCIs (gci32/(r21^p gci21) ~ 1) and a sane order.
out.gciConsistency = gci32/(r21^p * gci21);
out.asymptotic = out.monotonic ...
              && abs(p - opts.pFormal) <= opts.pTol ...
              && abs(out.gciConsistency - 1) <= 0.15;
if out.asymptotic
    out.note = 'in the asymptotic range';
else
    out.note = sprintf(['NOT clearly asymptotic: p = %.2f vs formal %.1f, ' ...
        'GCI consistency %.3f (want ~1). The band below is indicative only.'], ...
        p, opts.pFormal, out.gciConsistency);
end
end

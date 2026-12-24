function E = channel_errors(dataRoot, Retaus)
%CHANNEL_ERRORS  Measure gate G3: does the blocking term degrade the channel?
%
%   E = validation.channel_errors()
%
%   G3 in validation/targets.json is written against
%   "solver1d2d.channel_rsm at Retau in {550,1000}, eps2(U+) vs DNS", so this
%   runs exactly that: the SAME base model (SSG) with the blocking term ON and
%   OFF, at both Reynolds numbers, against Lee & Moser (2015).
%
%   ERROR MEASURE (stated, not implied)
%     eps2(q) = || q_model - q_DNS ||_2 / || q_DNS ||_2
%   evaluated on the DNS y+ stations that lie inside the solver's range, with
%   the wall point excluded (q_DNS = 0 there for the stresses). The model is
%   interpolated onto the DNS stations, never the reverse - resampling the
%   reference is how a comparison gets quietly flattered.
%
%   For the stresses the four non-zero channel components are combined:
%     eps2(R) = ||dR||_F / ||R_DNS||_F  over (11, 22, 33, 12).
%
%   OUTPUT (relative measures follow check_targets' 'relativeNotWorseThan'
%   convention: (new - base)/base, so NEGATIVE means the blocking term made
%   things better)
%     E.eps2_U_vs_base, E.eps2_R_vs_base   worst case over the Reynolds numbers
%     E.eps2_U_absolute                    worst case, blocking ON, vs DNS
%     E.perRe                              the underlying per-case numbers
%
%   NOTE ON WHAT THIS CAN AND CANNOT SETTLE.
%   solver1d2d/channel_rsm.m states that its quantitative agreement with DNS
%   is not established. This function measures that gap rather than assuming
%   it away. A large absolute error here is a real result about the closure as
%   currently constituted - it must NOT be remedied by adjusting CB, p or
%   nExp, which targets.json lists as forbidden for this gate.

if nargin < 1 || isempty(dataRoot), dataRoot = 'data'; end
if nargin < 2 || isempty(Retaus),   Retaus   = [550 1000]; end

n = numel(Retaus);
per = struct('Retau',{},'eps2U_on',{},'eps2U_off',{},'eps2R_on',{},'eps2R_off',{});

for i = 1:n
    Re  = Retaus(i);
    dns = dnsio.load_case(sprintf('LM%d', Re), dataRoot);

    [on,  wOn]  = local_solve(Re, true);
    [off, wOff] = local_solve(Re, false);

    per(i).Retau     = Re;
    per(i).relax     = [wOff wOn];
    per(i).eps2U_on  = local_eps2_U(on,  dns);
    per(i).eps2U_off = local_eps2_U(off, dns);
    per(i).eps2R_on  = local_eps2_R(on,  dns);
    per(i).eps2R_off = local_eps2_R(off, dns);
end

relU = arrayfun(@(p) (p.eps2U_on - p.eps2U_off)/p.eps2U_off, per);
relR = arrayfun(@(p) (p.eps2R_on - p.eps2R_off)/p.eps2R_off, per);

E.perRe            = per;
E.eps2_U_vs_base   = max(relU);                       % worst case over Re
E.eps2_R_vs_base   = max(relR);
E.eps2_U_absolute  = max(arrayfun(@(p) p.eps2U_on, per));
E.eps2_R_absolute  = max(arrayfun(@(p) p.eps2R_on, per));

fprintf('channel_errors:\n');
for i = 1:n
    fprintf(['  Retau %4d (relax off/on %.3f/%.3f) | eps2(U+) off %.4f on %.4f ' ...
             '(%+.2f%%) | eps2(R) off %.4f on %.4f (%+.2f%%)\n'], ...
        per(i).Retau, per(i).relax(1), per(i).relax(2), ...
        per(i).eps2U_off, per(i).eps2U_on, 100*relU(i), ...
        per(i).eps2R_off, per(i).eps2R_on, 100*relR(i));
end
end

% =========================================================================
function [o, w] = local_solve(Re, blocking)
%LOCAL_SOLVE  Run the channel to convergence, lowering relaxation if needed.
%
%   At Retau = 1000 the default relax = 0.05 does NOT converge: the residual
%   parks at 2.07e-3 forever because R_11 oscillates in the outer region
%   (y+ ~ 670). Lowering relaxation is one of G3's permittedRemediation
%   entries, and it is a legitimate one here because it changes only the path,
%   not the answer - 0.02, 0.01 and 0.005 all reach the SAME fixed point
%   (k_peak 2.9234, R11_peak 2.9606 to 5 significant figures). Falling back
%   automatically keeps the gate measurable without hand-picking a number per
%   case.
ladder = [0.05 0.02 0.01 0.005];
for w = ladder
    o = solver1d2d.channel_rsm(solver1d2d.channel_config( ...
          'Retau',Re,'model','SSG','blocking',blocking, ...
          'relax',w,'maxIter',60000,'verbose',false));
    if o.converged, return; end
end
error('validation:notConverged', ...
  ['Channel solver did not converge at Retau=%g (blocking=%d) for any ' ...
   'relaxation in %s. G3 cannot be measured - report this rather than ' ...
   'quoting a non-converged profile.'], Re, blocking, mat2str(ladder));
end

function e = local_eps2_U(m, d)
[ym, ~] = deal(m.yplus);
sel = d.yplus > 0 & d.yplus <= max(ym);
q   = interp1(ym, m.U, d.yplus(sel), 'linear');
ref = d.Uplus(sel);
e   = norm(q - ref) / norm(ref);
end

function e = local_eps2_R(m, d)
sel  = d.yplus > 0 & d.yplus <= max(m.yplus);
num2 = 0;  den2 = 0;
for c = 1:4                       % 11, 22, 33, 12 - the non-zero components
    q   = interp1(m.yplus, m.R(:,c), d.yplus(sel), 'linear');
    ref = d.R(sel, c);
    num2 = num2 + sum((q - ref).^2);
    den2 = den2 + sum(ref.^2);
end
e = sqrt(num2)/sqrt(den2);
end

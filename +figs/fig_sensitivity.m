function [h, T] = fig_sensitivity(runRoot, opts)
%FIG_SENSITIVITY  RETIRED 2026-08-13. Do not use.
%
%   This figure was built to sell U_b as a headline result, arguing that the
%   U_b error stays below EB-RSM across the identified range of C_B. That
%   headline has been demoted twice and no longer exists:
%
%     1. The "+0.14% U_b at C_B = 2.038" it was drawn around was measured at
%        t = 8000, mid-oscillation. The certified value is -13.61%.
%     2. The comparison it makes is against C_B = 0, which does not switch off
%        an added term - it DELETES EB-RSM's own near-wall redistribution, at a
%        cost of 30% of the bulk velocity in the plane channel. Against that
%        reference every curve on this figure looks good for the wrong reason.
%
%   U_b is now a BOUNDED SECONDARY result, and a bounded result belongs in the
%   text and in the certified Step-3 table, not in a figure built to sell a
%   demoted headline. It would also need four more certified C_B points
%   (cb_1p274, cb_3p2, cb_6p5, cb_8p152 are all still at t = 8000), i.e. about
%   160000 iterations spent certifying a sweep whose premise is withdrawn.
%
%   The certified secondary-flow story is carried by figs.fig_vwstress; the
%   certified anisotropy story by figs.fig_anisotropy.
%
%   The code below is left intact rather than deleted so the reasoning above
%   stays attached to what it describes, but the function refuses to run.

error('figs:retired', ...
    ['fig_sensitivity is RETIRED - see the header of this file. The C_B ' ...
     'sensitivity premise was withdrawn: C_B = 0 is not an EB-RSM baseline, ' ...
     'and the +0.14%% U_b it was drawn around was an unconverged artifact ' ...
     '(certified value -13.61%%). Use fig_vwstress and fig_anisotropy.']);

%#ok<*UNRCH>
%
%   [h, T] = figs.fig_sensitivity()
%
%   WHY THIS FIGURE EXISTS.
%   The a priori b_ij calibration determines C_B only weakly: the objective
%   rises just 1.34% between the optimum C_B = 2.038 and the EB-RSM value 5.0,
%   and the block-bootstrap 95% interval [1.274, >8.15] contains 5.0. The
%   a posteriori quantities are NOT flat in C_B, so a single calibrated number
%   would overstate what has been established. This figure reports the spread
%   instead of hiding it: the claim it supports is not "U_b error is +0.14%"
%   but "U_b error stays below EB-RSM across the identified range of C_B".
%
%   p IS HELD AT ITS RDT VALUE (0.8585) IN EVERY POINT ON THESE CURVES. Runs
%   made with a different p are not comparable and are excluded - mixing them
%   would confound the C_B sensitivity with a p sensitivity.
%
%   The upper end of the interval is CENSORED: the bootstrap tabulation grid
%   stopped at 8.152 and 10.3% of replicates were pinned there, so the true
%   97.5th percentile is above it. The shaded band is drawn to the grid edge
%   and the axis is annotated to say so.

if nargin < 1 || isempty(runRoot)
    runRoot = '\\wsl.localhost\Ubuntu\home\asus\run\duct';
end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'CBhat'),  opts.CBhat  = 2.0380;  end
if ~isfield(opts,'ci'),     opts.ci     = [1.274 8.152]; end
if ~isfield(opts,'ciCensoredAbove'), opts.ciCensoredAbove = true; end
% Iteration count every point must have reached, so the curve compares like
% with like. See the guard in local_one.
if ~isfield(opts,'tRequired'), opts.tRequired = 8000; end

s = figs.style();

% ---- reference values -------------------------------------------------
D = dnsio.load_case('SD_Re1000');
UbD = 19.0757;
[~, ic] = min(D.y.^2 + D.z.^2);
ref.Ub   = UbD;
ref.Ucl  = D.U(ic)*UbD;
ref.R11  = max(D.R(:,1));
ref.tRequired = opts.tRequired;

% ---- collect every run that used the RDT p ----------------------------
T = local_collect(runRoot, ref);
assert(height(T) >= 3, 'figs:tooFewPoints', ...
    ['Only %d C_B points found at p = 0.8585. The sensitivity curve needs the ' ...
     'sweep to have completed.'], height(T));

% BASELINES, AND A CORRECTION TO WHAT C_B = 0 MEANS.
%
% C_B = 0 is NOT "the new term switched off, leaving EB-RSM". The blocking term
% reuses EB-RSM's own near-wall redistribution bracket and only replaces its
% coefficient 5(1-alpha^3) by C_B*Lambda; with nExp = 3 and a single wall the
% two coincide at C_B = 5. So C_B = 0 DELETES EB-RSM's near-wall redistribution
% and is a far more destructive ablation than intended. Verified in the plane
% channel at Re_tau = 395 at fixed bulk velocity:
%
%     stock EB-RSM          U_b/u_tau 17.588   (+0.24% vs DNS 17.545)
%     ours, C_B = 5, 1 grp  U_b/u_tau 17.546   (+0.00%)  <- reduction verified
%     ours, C_B = 0         U_b/u_tau 12.221   (-30.34%)
%
% The model to beat is therefore EB-RSM, and the honest ablation for the
% multi-wall composition is C_B = 5 one group vs C_B = 5 two groups. C_B = 0 is
% still drawn, but labelled for what it is.
base = local_one(runRoot, 'base',  ref);          % C_B = 0 (p is inert there)
ebr  = local_one(runRoot, 'EBRSM', ref, true);    % stock model, no C_B
assert(~isempty(ebr), 'figs:noEBRSM', ...
    ['EB-RSM reference run not readable at %s. It is the model this figure ' ...
     'exists to be compared against; drawing without it would be misleading.'], ...
    fullfile(runRoot,'EBRSM'));

h = figure('Position',[60 60 1180 360]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
qty = {'errUb','errR11','errUcl'};
ttl = {'U_b error (%)','max R_{11} error (%)','U_{cl}^+ error (%)'};
for q = 1:3
    ax = nexttile; hold on
    % Plot the data FIRST, then size the axes to it, then shade. Drawing the
    % band first forced ylim to the patch's own extent and squeezed every
    % curve into a thin strip in the middle of the panel.
    plot(T.CB, T.(qty{q}), '-o', 'Color', s.colors(3,:), ...
         'LineWidth', s.lineWidth, 'MarkerSize', s.markerSize, ...
         'MarkerFaceColor', s.colors(3,:));
    vals = [T.(qty{q}); 0; ebr.(qty{q})];
    if ~isempty(base), vals(end+1) = base.(qty{q}); end %#ok<AGROW>
    pad = 0.10*max(range(vals), eps);
    yl  = [min(vals)-pad, max(vals)+pad];
    ylim(yl);  xlim([0 max(T.CB)*1.05]);

    local_band(opts, s, yl);
    yline(0, 'k-', 'LineWidth', 1.0);                        % DNS
    yline(ebr.(qty{q}), '--', 'Color', s.colors(2,:), ...
          'LineWidth', s.lineWidth, 'Label','EB-RSM', ...
          'LabelHorizontalAlignment','left', ...
          'LabelVerticalAlignment','bottom', 'FontSize', s.fontSize-2);
    if ~isempty(base)
        yline(base.(qty{q}), ':', 'Color', s.colors(4,:), ...
              'LineWidth', s.lineWidth, ...
              'Label','C_B = 0 (EB-RSM wall term deleted)', ...
              'LabelHorizontalAlignment','right', ...
              'LabelVerticalAlignment','top', 'FontSize', s.fontSize-3);
    end
    xline(opts.CBhat, '-', 'Color', s.colors(5,:), 'LineWidth', s.lineWidth);

    % Where the model stops beating EB-RSM.
    xc = local_crossing(T.CB, T.(qty{q}), ebr.(qty{q}));
    if ~isnan(xc)
        plot(xc, ebr.(qty{q}), 'v', 'Color', s.colors(2,:), ...
             'MarkerFaceColor','w', 'MarkerSize', s.markerSize+2, ...
             'LineWidth', s.lineWidth);
        text(xc, ebr.(qty{q}) - 0.055*range(yl), sprintf('C_B=%.1f', xc), ...
             'Color', s.colors(2,:), 'FontSize', s.fontSize-2, ...
             'HorizontalAlignment','center', 'VerticalAlignment','top');
    end

    xlabel('C_B');  ylabel(ttl{q});
    set(gca,'FontSize',s.fontSize, 'Layer','top');  box on; grid on
end
% One title over the whole layout. As a title on panel 1 it was clipped at the
% left edge of the figure.
sgtitle({sprintf('Square duct, Re_\\tau = 1000   (p = 0.8585 fixed)'), ...
         sprintf('calibrated C_B = %.3f,  95%% CI [%.2f, >%.2f]', ...
                 opts.CBhat, opts.ci(1), opts.ci(2))}, ...
        'FontSize', s.fontSize, 'FontWeight','normal');
figs.save_fig(h, 'F_sensitivity');
end

% =========================================================================
function local_band(opts, s, yl)
%LOCAL_BAND  Shade the identified C_B interval, behind the data.
x = opts.ci;
p = patch([x(1) x(2) x(2) x(1)], [yl(1) yl(1) yl(2) yl(2)], ...
      s.colors(3,:), 'FaceAlpha', 0.10, 'EdgeColor','none', ...
      'HandleVisibility','off');
uistack(p, 'bottom');
if opts.ciCensoredAbove
    % Make the censoring visible rather than implying a hard upper limit:
    % 10.3% of bootstrap replicates were pinned at this edge, so the true
    % 97.5th percentile lies above it.
    plot([x(2) x(2)], yl, '-.', 'Color', [0.45 0.45 0.45], 'LineWidth', 1.1, ...
         'HandleVisibility','off');
    text(x(2), yl(2)-0.05*range(yl), ' CI open above ', ...
         'HorizontalAlignment','right', 'Color',[0.35 0.35 0.35], ...
         'FontSize', s.fontSize-3);
end
end

function xc = local_crossing(x, y, yref)
%LOCAL_CROSSING  First C_B at which the curve crosses the EB-RSM level.
xc = NaN;
d  = y - yref;
k  = find(sign(d(1:end-1)) ~= sign(d(2:end)), 1);
if isempty(k), return; end
xc = x(k) - d(k)*(x(k+1)-x(k))/(d(k+1)-d(k));
end

function T = local_collect(runRoot, ref)
%LOCAL_COLLECT  Every cb_* run, plus calib2, that used p = 0.8585.
d = dir(fullfile(runRoot, 'cb_*'));
names = {d([d.isdir]).name};
names{end+1} = 'calib2';
CB = []; eUb = []; eR11 = []; eUcl = [];
for i = 1:numel(names)
    r = local_one(runRoot, names{i}, ref);
    if isempty(r), continue; end
    CB(end+1,1)   = r.CB;    %#ok<AGROW>
    eUb(end+1,1)  = r.errUb; %#ok<AGROW>
    eR11(end+1,1) = r.errR11;%#ok<AGROW>
    eUcl(end+1,1) = r.errUcl;%#ok<AGROW>
end
T = table(CB, eUb, eR11, eUcl, ...
          'VariableNames', {'CB','errUb','errR11','errUcl'});
T = sortrows(T, 'CB');
end

function r = local_one(runRoot, name, ref, isBaseline)
%LOCAL_ONE  Read one case and score it. Returns [] if p is not the RDT value.
%   isBaseline: for reference models such as OpenFOAM's own EBRSM, which have
%   no confinementRSMCoeffs at all. Without this they would fail the C_B lookup
%   and be dropped SILENTLY, quietly removing the very line the figure is
%   meant to be compared against.
if nargin < 4, isBaseline = false; end
r = [];
cd_ = fullfile(runRoot, name);
tp  = fullfile(cd_, 'constant', 'turbulenceProperties');
if ~isfile(tp), return; end
txt = fileread(tp);
cb  = local_num(txt, 'CB');
pc  = local_num(txt, 'pComp');
if isBaseline
    cb = NaN;                      % no C_B; it is not a point on the curve
else
    if isnan(cb), return; end
    % C_B = 0 makes p inert (Lambda enters only as C_B*Lambda), so that run is
    % admissible whatever p says. Every other run must use the RDT value.
    if cb > 0 && (isnan(pc) || abs(pc - 0.8585) > 1e-6)
        return
    end
end
% EVERY POINT ON THIS CURVE MUST BE CONVERGED - not merely at a common
% iteration count. Matching iteration counts guarantees nothing: at t = 8000
% these runs were 13-37% out of the exact momentum balance, and one crossed
% the DNS bulk velocity mid-oscillation. figs.read_certified applies the force
% balance instead, and names anything it drops.
[sIn, cinfo] = figs.read_certified(runRoot, name);
if ~cinfo.ok
    warning('figs:notConverged', ...
        'fig_sensitivity: dropping "%s" - %s', name, cinfo.reason);
    r = [];
    return
end
w  = local_w(sIn.y, sIn.z);
Ub = sum(w.*sIn.U(:,1))/sum(w);
[~, ic] = min(sIn.y.^2 + sIn.z.^2);
r.CB     = cb;
r.errUb  = 100*(Ub               - ref.Ub )/ref.Ub;
r.errUcl = 100*(sIn.U(ic,1)      - ref.Ucl)/ref.Ucl;
r.errR11 = 100*(max(sIn.R(:,1))  - ref.R11)/ref.R11;
end

function v = local_num(txt, key)
t = regexp(txt, ['\n\s*' key '\s+([0-9.eE+-]+)\s*;'], 'tokens', 'once');
if isempty(t), v = NaN; else, v = str2double(t{1}); end
end

function w = local_w(y, z)
[yu,~,iy] = uniquetol(y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(z, 1e-7, 'DataScale', 1);
dy = local_dv(yu);  dz = local_dv(zu);
w  = dy(iy(:)).*dz(iz(:));
end
function d = local_dv(v)
v = v(:);  e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)];  d = diff(e);
end

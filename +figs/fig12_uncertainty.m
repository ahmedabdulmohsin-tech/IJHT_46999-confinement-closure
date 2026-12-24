function h = fig12_uncertainty(boot, qoi)
%FIG12_UNCERTAINTY  Calibration uncertainty propagated to the QoIs (F12).
%
%   h = figs.fig12_uncertainty(boot)
%   h = figs.fig12_uncertainty(boot, qoi)
%
%   boot : output of calib.bootstrap_ci - resample the calibration cases with
%          replacement, refit, keep the coefficient ensemble. Needs
%            .samples [B x nParam]   refitted coefficients, one row per draw
%            .names   {1 x nParam}   parameter names
%   qoi  : optional struct array of quantities of interest propagated FROM
%          that ensemble, each with .name, .values [B x 1] and .units.
%
%   WHAT THIS FIGURE IS FOR.
%   The solver is deterministic, so there are no repeats in the ML sense. The
%   uncertainty that matters comes from the calibration data: resample the
%   calibration residuals, refit, and carry the resulting spread in the
%   coefficients through to the quantities the paper actually claims.
%
%   WHY IT ERRORS RATHER THAN PLOTTING SOMETHING.
%   An earlier version bootstrapped DNS cross-plane GRID POINTS of a |b_23|
%   field. That is not a valid interval: grid points of a resolved field are
%   strongly spatially correlated, not independent samples, so resampling them
%   gives an interval that is meaninglessly tight - it shrinks as the mesh is
%   refined - and says nothing about the model. It has been removed, not
%   relabelled.
%
%   Nothing is plotted until calib.bootstrap_ci has actually run. At the time
%   of writing it cannot: calib.objective -> apriori.apriori_test needs
%   dns.alpha, dns.n, dns.S, dns.Om and dns.phiDNS, and
%   dnsio.to_apriori_struct still raises 'dnsio:mapNotImplemented'. Nu and f
%   additionally need a thermal duct solver, which does not exist. So this
%   errors, by design.

if nargin < 1 || isempty(boot) || ~isstruct(boot) ...
        || ~isfield(boot,'samples') || isempty(boot.samples)
    error('figs:noCalibration', ...
      ['F12 needs a calibration ensemble from calib.bootstrap_ci and none was ' ...
       'supplied.\n' ...
       'That chain is currently blocked: calib.objective -> apriori.apriori_test ' ...
       'requires dns.alpha, dns.n, dns.S, dns.Om and dns.phiDNS, and ' ...
       'dnsio.to_apriori_struct still errors with dnsio:mapNotImplemented.\n' ...
       'Run WP2/WP3 first. Do NOT substitute a placeholder distribution, and do ' ...
       'not resample DNS grid points - they are spatially correlated, so the ' ...
       'resulting interval is not a confidence interval.']);
end

X     = boot.samples;
nP    = size(X,2);
names = local_names(boot, nP);

hasQoI = nargin > 1 && ~isempty(qoi);
nQ = 0;
if hasQoI
    nQ = numel(qoi);
    for i = 1:nQ
        assert(isfield(qoi(i),'values') && ~isempty(qoi(i).values), ...
          'figs:emptyQoI', ...
          ['QoI "%s" carries no propagated values. Propagate the coefficient ' ...
           'ensemble through the solver rather than plotting an empty axis.'], ...
           local_get(qoi(i),'name','<unnamed>'));
    end
end

s = figs.style();
h = figure;
tiledlayout(1, nP + nQ, 'Padding','compact','TileSpacing','compact');

for i = 1:nP
    nexttile;  local_hist(X(:,i), names{i}, '', s);
end
for i = 1:nQ
    nexttile;
    local_hist(qoi(i).values, local_get(qoi(i),'name',sprintf('QoI %d',i)), ...
               local_get(qoi(i),'units',''), s);
end

figs.save_fig(h, 'F12_uncertainty');
end

% =========================================================================
function local_hist(v, name, units, s)
%LOCAL_HIST  One bootstrap distribution with its percentile interval.
%
%   The magnitude is factored out of the tick labels ONCE, explicitly. The
%   previous version let MATLAB apply an axis-wide x10^-3 offset that then got
%   cropped, so the ticks read 6.85-7.05 while the title said 0.006954 - the
%   same number shown in two incompatible scales.
v  = sort(v(:));
lo = prctile(v, 2.5);  hi = prctile(v, 97.5);  md = median(v);

[sc, suf] = local_scale(md);
histogram(v/sc, 30, 'FaceColor', s.colors(3,:), 'EdgeColor','none'); hold on
yl = ylim;
plot([lo lo]/sc, yl, 'k--', [hi hi]/sc, yl, 'k--', 'LineWidth', 1);
plot([md md]/sc, yl, '-', 'Color', s.colors(2,:), 'LineWidth', 1.5);
ylim(yl);

lbl = name;
if ~isempty(units), lbl = sprintf('%s  [%s]', name, units); end
if ~isempty(suf),   lbl = sprintf('%s  (%s)', lbl, suf);    end
xlabel(lbl);  ylabel('bootstrap draws');
title(sprintf('%.4g  [%.4g, %.4g]', md, lo, hi), ...
      'FontWeight','normal','FontSize',max(s.fontSize-1,7));
set(gca,'FontSize',s.fontSize);
end

function [sc, suf] = local_scale(m)
sc = 1; suf = '';
if m == 0 || ~isfinite(m), return; end
e = floor(log10(abs(m)));
if e < -2 || e > 3
    sc  = 10^e;
    suf = sprintf('\\times10^{%d}', e);
end
end

function n = local_names(boot, nP)
n = cell(1,nP);
for i = 1:nP, n{i} = sprintf('x_%d', i); end
if isfield(boot,'names') && numel(boot.names) == nP
    n = boot.names;
end
end

function v = local_get(st, f, dflt)
v = dflt;
if isfield(st, f) && ~isempty(st.(f)), v = st.(f); end
end

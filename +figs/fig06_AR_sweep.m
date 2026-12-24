function h = fig06_AR_sweep(Tc, Tpk)
%FIG06_AR_SWEEP  Secondary-flow intensity vs aspect ratio (F6).
%
%   THE PIVOTAL FIGURE OF THE PAPER. If the model does not track the DNS trend
%   across AR while calibrated at AR = 1 only, the confinement claim fails and
%   the falsification criterion in docs/PLAN.md 4.4 is met.
%
%   h = figs.fig06_AR_sweep(Tc)         % (a) centreplane only
%   h = figs.fig06_AR_sweep(Tc, Tpk)    % (a) centreplane, (b) peak
%
%   Tc  : centreplane metric - AR, Retau_c, then one column per model (+ 'DNS')
%   Tpk : peak metric, same shape
%
%   PANEL ORDER, AND WHY IT CHANGED.
%   The centreplane measure is now the PRIMARY panel and the peak measure the
%   secondary one. The plan originally specified U_s^max/U_b (Table T7), but
%   the DNS shows that quantity is essentially independent of aspect ratio:
%   0.0195-0.0222 for every AR from 1 to 14.4, because the peak always sits
%   about 0.6 half-heights from the side wall. It is set by the corner vortex
%   and never sees the aspect ratio. A flat target is not a test - a model
%   returning the constant 0.02 would have matched it perfectly while being
%   blind to confinement.
%
%   The centreplane secondary velocity falls by more than an order of
%   magnitude over the same sweep as the side walls move apart. That is the
%   confinement signal, it is what Vinuesa, Schlatter & Nagib (2018) are
%   describing when they conclude AR > 10 is needed for channel-like
%   centreplane conditions, and G6's criterion in validation/targets.json is
%   now written against it.
%
%   MODEL CURVES. Every column other than AR/Retau_c is plotted automatically,
%   so model results appear here as soon as a duct solver produces them. At
%   the time of writing +solver1d2d contains only the 1-D channel solver, so
%   no model prediction exists at any aspect ratio and the panels carry DNS
%   alone. A curve is never drawn for a model that has not been run.

s = figs.style();
h = figure;
twoPanel = nargin > 1 && ~isempty(Tpk);
if twoPanel
    tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
    nexttile;
end

local_panel(Tc, s, 'U_s^{centreplane} / U_b');
set(gca,'YScale','log');
if twoPanel
    title({'(a) centreplane:','the confinement signal'},'FontWeight','normal');
    nexttile;
    local_panel(Tpk, s, 'U_s^{max} / U_b');
    % Anchor the peak panel at zero. Auto-scaling a ~13% spread fills the axes
    % with what looks like a strong trend and visually contradicts the point
    % this panel exists to make.
    yl = ylim;  ylim([0 max(yl(2), 1.25*max(local_data(Tpk)))]);
    title({'(b) peak: corner-set,','AR-independent'},'FontWeight','normal');
end
figs.save_fig(h, 'F06_AR_sweep');
end

% =========================================================================
function local_panel(T, s, ylab)
cols = setdiff(T.Properties.VariableNames, {'AR','Retau_c'}, 'stable');
for i = 1:numel(cols)
    mk = 'o'; if strcmpi(cols{i},'DNS'), mk = 's'; end
    plot(T.AR, T.(cols{i}), [s.styles{mod(i-1,5)+1} mk], ...
         'Color', s.colors(mod(i-1,5)+1,:), 'LineWidth', s.lineWidth, ...
         'MarkerSize', s.markerSize); hold on
end
xlabel('aspect ratio  AR'); ylabel(ylab);
legend(cols, 'Location','best','Box','off');
grid on; set(gca,'FontSize',s.fontSize,'XScale','log');
xticks([1 3 5 7 10 14.4]); xticklabels({'1','3','5','7','10','14.4'});
end

function v = local_data(T)
cols = setdiff(T.Properties.VariableNames, {'AR','Retau_c'}, 'stable');
v = [];
for i = 1:numel(cols), v = [v; T.(cols{i})(:)]; end %#ok<AGROW>
end

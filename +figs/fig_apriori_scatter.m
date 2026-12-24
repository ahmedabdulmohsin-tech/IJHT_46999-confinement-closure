function h = fig_apriori_scatter(runs, bDNS, comps)
%FIG_APRIORI_SCATTER  Modelled vs DNS anisotropy, a priori (scatter form).
%
%   h = figs.fig_apriori_scatter(runs, bDNS)
%   h = figs.fig_apriori_scatter(runs, bDNS, [2 6])   % pick components
%
%   runs  : struct array with .b [N x 6] and .label
%   bDNS  : [N x 6] DNS anisotropy on the same points
%   comps : Voigt indices to plot, default [2 6] = b_22 and b_23
%
%   PRESENTATION FOLLOWS THE REFERENCE LITERATURE, NOT OUR OWN INVENTION.
%   Modesti & Pirozzoli (2022, J. Fluid Mech. 940 A16 / arXiv:2203.07878)
%   assess a priori model accuracy with scatter plots of the modelled
%   quantity against the DNS quantity, "in which the axis bisector indicates
%   ideal model behavior" (their figure 16), and report the correlation
%   coefficient in a table (their table 3). Modesti (2020) does the same for
%   the anisotropy tensor, which is where the b_22 and b_23 targets in
%   validation/targets.json come from.
%
%   The correlation printed on each panel is their equation (5.10),
%
%       C~ = [<q q~> - <q><q~>] / sqrt( (<q^2>-<q>^2)(<q~^2>-<q~>^2) )
%
%   averaged over the duct cross-section - i.e. the Pearson coefficient, which
%   is what apriori.correlation_Cij computes. Same metric, so the numbers are
%   directly comparable with the published ones.
%
%   b_23 is the load-bearing component: it drives the secondary flow, and it
%   is the one a linear eddy-viscosity model cannot produce at all.

if nargin < 3 || isempty(comps), comps = [2 6]; end
names = {'b_{11}','b_{22}','b_{33}','b_{12}','b_{13}','b_{23}'};
s = figs.style();

nR = numel(runs);  nC = numel(comps);
h  = figure;
tiledlayout(nR, nC, 'Padding','compact', 'TileSpacing','compact');

for i = 1:nR
    Ct = apriori.correlation_Cij(runs(i).b, bDNS);
    for j = 1:nC
        m = comps(j);
        nexttile;
        x = bDNS(:,m);  y = runs(i).b(:,m);

        % Thin the cloud: 65k markers is an opaque blob in print and hides
        % the structure the panel is meant to show.
        step = max(1, round(numel(x)/4000));
        plot(x(1:step:end), y(1:step:end), '.', 'MarkerSize', 3, ...
             'Color', s.colors(mod(i,size(s.colors,1))+1,:)); hold on

        % axis bisector = ideal model behaviour
        lim = [min([x;y]) max([x;y])];
        pad = 0.05*diff(lim) + eps;
        lim = [lim(1)-pad, lim(2)+pad];
        plot(lim, lim, 'k-', 'LineWidth', 1.0);
        axis equal;  xlim(lim);  ylim(lim);  grid on; box on

        xlabel(sprintf('%s  (DNS)', names{m}));
        ylabel(sprintf('%s  (model)', names{m}));
        title(sprintf('%s   $\\tilde{C}$ = %.3f', runs(i).label, Ct(m)), ...
              'Interpreter','latex', 'FontWeight','normal', ...
              'FontSize', max(s.fontSize-1,7));
        set(gca,'FontSize',max(s.fontSize-1,7));
    end
end
figs.save_fig(h, 'F07b_apriori_scatter');
end

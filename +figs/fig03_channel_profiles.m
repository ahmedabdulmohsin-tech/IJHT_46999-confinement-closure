function h = fig03_channel_profiles(runs, dns)
%FIG03_CHANNEL_PROFILES  U+ and R_ij+ in the channel, DNS vs models (F3).
%   runs : struct array from solver1d2d.channel_rsm, each with a .label
%   dns  : (optional) struct with .yplus, .Uplus, .R
%
%   ALL FOUR normal/shear components are plotted, R_11 INCLUDED. An earlier
%   version of this figure showed only R_22, R_33 and -u'v'. That happened to
%   omit R_11, which is the component the 1-D solver misses by the widest
%   margin (peak ~2.8 against ~7.6 in Lee & Moser at Re_tau = 550). A figure
%   that leaves out the worst-fitting component flatters the model; the point
%   of this panel is to show where the closure stands, including where it is
%   wrong.
%
%   Black is reserved for DNS. Model colours start at index 2 of figs.style()
%   so no closure shares the reference's colour.
s = figs.style();
% Explicit width. At the default figure size the legend tile was too narrow for
% the model labels and they were clipped mid-word ("EB-RSM (stock", "C_B = 0
% (EB-RSM"), which reads as a missing legend entry rather than a wide one.
h = figure('Position',[40 40 1280 720]);
tiledlayout(2,3,'Padding','compact','TileSpacing','compact');

% ---- U+ ---------------------------------------------------------------
nexttile;
for i = 1:numel(runs)
    semilogx(max(runs(i).yplus,1e-2), runs(i).U, s.styles{mod(i-1,5)+1}, ...
        'Color', s.colors(mod(i,size(s.colors,1))+1,:), 'LineWidth', s.lineWidth); hold on
end
if nargin > 1 && ~isempty(dns)
    semilogx(max(dns.yplus,1e-2), dns.Uplus, 'k.', 'MarkerSize', 6);
end
xlabel('y^+'); ylabel('U^+'); grid on;
xlim([0.1 max(runs(1).yplus)]); xticks([0.1 1 10 100]);
set(gca,'FontSize',s.fontSize);

% ---- the four stress components ---------------------------------------
comps = {1,'R_{11}^+'; 2,'R_{22}^+'; 3,'R_{33}^+'; 4,'-{\itu''v''}^+'};
for c = 1:4
    nexttile;
    m = comps{c,1};
    for i = 1:numel(runs)
        v = runs(i).R(:,m); if m == 4, v = -v; end
        plot(runs(i).yplus, v, s.styles{mod(i-1,5)+1}, ...
             'Color', s.colors(mod(i,size(s.colors,1))+1,:), 'LineWidth', s.lineWidth); hold on
    end
    if nargin > 1 && ~isempty(dns) && isfield(dns,'R')
        v = dns.R(:,m); if m == 4, v = -v; end
        plot(dns.yplus, v, 'k.', 'MarkerSize', 6);
    end
    xlabel('y^+'); ylabel(comps{c,2}); grid on; set(gca,'FontSize',s.fontSize);
end

% ---- legend in the spare tile -----------------------------------------
nexttile;
axis off; hold on
lbl = {};
for i = 1:numel(runs)
    plot(nan, nan, s.styles{mod(i-1,5)+1}, ...
         'Color', s.colors(mod(i,size(s.colors,1))+1,:), 'LineWidth', s.lineWidth);
    lbl{end+1} = runs(i).label; %#ok<AGROW>
end
if nargin > 1 && ~isempty(dns)
    plot(nan, nan, 'k.', 'MarkerSize', 10); lbl{end+1} = 'DNS';
end
legend(lbl, 'Location','west', 'Box','off', 'FontSize', s.fontSize);

figs.save_fig(h, 'F03_channel_profiles');
end

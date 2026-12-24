function h = fig07_barycentric(curves)
%FIG07_BARYCENTRIC  Anisotropy trajectories in the barycentric map (F7).
%   [Banerjee, Krahl, Durst & Zenger 2007, J. Turbulence 8:N32]
%
%   curves : struct array with
%              .b     [N x 6] anisotropy tensor, Voigt
%              .label legend text
%              .kind  'dns' or 'model' (optional; controls markers vs lines)
%
%   DNS paths are drawn as open markers and model paths as lines, so the two
%   separate in print as well as in colour. Model curves are only ever passed
%   in by the caller from a CONVERGED solver run - nothing here synthesises
%   one.
%
%   Triangle corners: 1C = (1,0), 2C = (0,0), 3C = (0.5, sqrt(3)/2). Near-wall
%   turbulence is two-component and sits on the 1C-2C edge; the interior
%   relaxes toward 3C.

s = figs.style();
h = figure;

T = [1 0; 0 0; 0.5 sqrt(3)/2; 1 0];
plot(T(:,1), T(:,2), 'k-', 'LineWidth', 1.0); hold on
text(1.02, -0.03, '1C', 'FontSize', s.fontSize);
text(-0.07, -0.03, '2C', 'FontSize', s.fontSize);
text(0.52, sqrt(3)/2 + 0.04, '3C', 'FontSize', s.fontSize, ...
     'HorizontalAlignment','left');

% Keep an explicit handle per curve. The triangle outline is already on the
% axes, so passing labels alone to legend() silently assigns every label to
% the wrong curve.
lbl = {};  hc = gobjects(1, numel(curves));
for i = 1:numel(curves)
    [xc, yc] = apriori.barycentric(curves(i).b);
    col = s.colors(mod(i-1, size(s.colors,1))+1, :);
    if isfield(curves(i),'kind') && strcmpi(curves(i).kind, 'dns')
        % DNS as a thin line with SUBSAMPLED markers. Plotting one marker per
        % DNS station (200-900 of them) merges into a solid blob at print
        % size, which reads as a thick band rather than a trajectory.
        plot(xc, yc, '-', 'Color', col, 'LineWidth', 0.8);
        step = max(1, round(numel(xc)/18));
        hc(i) = plot(xc(1:step:end), yc(1:step:end), 'o', 'Color', col, ...
                     'MarkerSize', 4, 'LineWidth', 0.8, ...
                     'MarkerFaceColor', 'w');
    else
        hc(i) = plot(xc, yc, s.styles{mod(i-1,numel(s.styles))+1}, ...
                     'Color', col, 'LineWidth', s.lineWidth+0.3);
    end
    % Mark the wall end of each trajectory. Without it the reader cannot tell
    % which end is the wall and which the centreline, and the two-component
    % wall limit is the whole point of the panel.
    plot(xc(1), yc(1), 's', 'Color', col, 'MarkerSize', 7, ...
         'MarkerFaceColor', col, 'HandleVisibility','off');
    lbl{end+1} = curves(i).label; %#ok<AGROW>
end
% One annotation, not one per curve.
text(0.5, -0.075, ...
     'filled square = wall  \rightarrow  open path = towards centreline', ...
     'HorizontalAlignment','center', 'FontSize', max(s.fontSize-3,6), ...
     'Color', [0.35 0.35 0.35]);

% Crop to the triangle. The previous layout put the legend outside the axes,
% which left roughly half the canvas empty; the unused upper-left corner of
% the triangle holds it instead.
axis equal
xlim([-0.12 1.12]);  ylim([-0.10 sqrt(3)/2 + 0.30]);
axis off
legend(hc, lbl, 'Location','northwest', 'Box','off', ...
       'FontSize', max(s.fontSize-2,7));
set(gca,'FontSize',s.fontSize);
figs.save_fig(h, 'F07_barycentric');
end

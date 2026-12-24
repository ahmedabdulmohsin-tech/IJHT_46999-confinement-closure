function h = fig05_secondary(runs, dns, opts)
%FIG05_SECONDARY  U contours and secondary-flow vectors in a duct quadrant (F05).
%
%   h = figs.fig05_secondary(runs, dns)
%
%   runs : struct array with .label .y .z .U .V .W .Ub (and .converged,
%          .residual). Both solver1d2d.duct_rsm output and foam.to_runstruct
%          output satisfy this, so the MATLAB reference solver and the
%          OpenFOAM implementation can be drawn on the same axes - which is
%          what the WP6 cross-verification is for.
%   dns  : (optional) dnsio.load_case struct for the same geometry
%   opts.quadrant : true (default) - crop a full duct to its lower-left
%          quadrant, so every panel shows the same region as the DNS.
%
%   Secondary flow of the second kind is driven entirely by the anisotropy of
%   the Reynolds stresses; an isotropic eddy viscosity predicts none at all.
%   This is the panel where the closure either produces the corner-driven
%   vortex pair or does not.
%
%   Only CONVERGED runs are drawn. A duct solution that is still evolving has a
%   secondary-flow magnitude that depends on where the iteration happened to
%   stop, and plotting it would misrepresent the model.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'quadrant'),  opts.quadrant  = true;  end
% The steady residual of a duct RSM decays like 1/it, so requiring 1e-7 would
% reject every run for ever. The convergence that matters is of the plotted
% quantity: figs.check_stationary compares successive checkpoints of U_s,max.
if ~isfield(opts,'requireConverged'), opts.requireConverged = true; end

s = figs.style();
keep = true(1, numel(runs));
for i = 1:numel(runs)
    if opts.requireConverged && isfield(runs(i),'converged') && ~runs(i).converged
        warning('figs:notConverged', ...
          'F05: dropping "%s" - not converged (res %.2e).', ...
          runs(i).label, runs(i).residual);
        keep(i) = false;
    end
end
runs = runs(keep);
assert(~isempty(runs), 'figs:noConvergedRun', ...
  ['F05 has no converged duct solution to draw. Fix convergence rather ' ...
   'than plotting a partially evolved field.']);

hasDns = nargin > 1 && ~isempty(dns);
h = figure('Position', [80 80 260*(numel(runs)+hasDns) 300]);
tiledlayout(1, numel(runs) + hasDns, 'Padding','compact','TileSpacing','compact');

for i = 1:numel(runs)
    nexttile;
    o = runs(i);
    [Y, Z, U, V, W] = local_grid(o.y, o.z, o.U, o.V, o.W, opts.quadrant);
    Ub = o.Ub;
    local_panel(Z, Y, U/Ub, W/Ub, V/Ub, ...
        sprintf('%s\nU_s^{max}/U_b = %.4f', o.label, max(hypot(V(:),W(:)))/Ub), s);
    if i == 1, ylabel('y / h'); else, ylabel(''); end
end

if hasDns
    nexttile;
    ny = dns.ny;  nz = dns.nz;
    % ORIENTATION. The DNS quadrant is published on y, z in [-1, 0] with the
    % walls at -1 and the duct centre at 0. Mapping with abs() would MIRROR the
    % panel, so the two sides of the figure would read as different flows.
    % Shift instead, to the same [-1,0] frame the model panels are cropped to.
    local_panel(reshape(dns.z,ny,nz), reshape(dns.y,ny,nz), ...
                reshape(dns.U,ny,nz), ...
                reshape(dns.W,ny,nz), reshape(dns.V,ny,nz), ...
                sprintf('DNS\nU_s^{max}/U_b = %.4f', ...
                        max(hypot(dns.V, dns.W))), s);
    ylabel('');
end

figs.save_fig(h, 'F05_secondary');
end

% =========================================================================
function [Y, Z, U, V, W] = local_grid(y, z, u, v, w, quadrant)
%LOCAL_GRID  Reshape cell-centre lists onto their structured grid.
%   blockMesh produces a structured mesh, so the cell centres take only ny
%   distinct y values and nz distinct z values; recovering the grid is exact
%   and involves no interpolation.
if quadrant
    m = y <= 0 & z <= 0;
    if ~any(m), m = true(size(y)); end     % already a quadrant
    y = y(m); z = z(m); u = u(m); v = v(m); w = w(m);
end
[yu, ~, iy] = unique(round(y, 10));
[zu, ~, iz] = unique(round(z, 10));
ny = numel(yu);  nz = numel(zu);
assert(numel(y) == ny*nz, 'figs:notStructured', ...
    'F05: %d cells do not form a %d x %d grid.', numel(y), ny, nz);
lin = sub2ind([ny nz], iy, iz);
Y = zeros(ny,nz);  Z = Y;  U = Y;  V = Y;  W = Y;
Y(lin) = y;  Z(lin) = z;  U(lin) = u;  V(lin) = v;  W(lin) = w;
end

function local_panel(Z, Y, U, Vz, Vy, ttl, s)
%LOCAL_PANEL  Streamwise contours with the in-plane velocity as arrows.
contourf(Z, Y, U, 14, 'LineColor','none'); hold on
% Subsample the arrows to a fixed target count: the model and DNS grids differ
% in size, so a fixed stride would give the two panels different arrow
% densities and make them look like different flows.
[ny, nz] = size(Z);
qi = 1:max(1,round(ny/16)):ny;
qj = 1:max(1,round(nz/16)):nz;
quiver(Z(qi,qj), Y(qi,qj), Vz(qi,qj), Vy(qi,qj), 1.6, ...
       'Color','w', 'LineWidth', 0.7);
axis equal tight
xlabel('z / h');  ylabel('y / h');
title(ttl, 'FontWeight','normal', 'FontSize', max(s.fontSize-1,7));
set(gca,'FontSize',s.fontSize);
end

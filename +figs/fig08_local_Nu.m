function R = fig08_local_Nu(tag, runRoot, dataRoot)
%FIG08_LOCAL_NU  Local Nusselt number around the cross-section perimeter.
%
%   R = figs.fig08_local_Nu('E')      % Re_tau = 1055
%
%   THE QUANTITY. Nu_local/Nu_avg along one wall, from the corner to the wall
%   centre. Because Nu = D_h*(dT/dn)/T_b and both D_h and T_b are properties of
%   the whole cross-section, the ratio Nu_local/Nu_avg is exactly the ratio of
%   local to perimeter-averaged wall heat flux. Every scale cancels, so model
%   and DNS are compared with no normalisation choice left open. That matters
%   here: an earlier version of this project reported a stress comparison whose
%   normalisation was unresolved, and the comparison had to be withdrawn.
%
%   THE DNS SIDE. Modesti & Pirozzoli give theta^* = theta/theta_tau, where
%   theta_tau is built on the PERIMETER-AVERAGED wall flux. Inside the
%   conductive sublayer theta^+ = Pr*y^+ scaled by the LOCAL flux, so
%
%       q_local/q_avg = theta^*(first cell) / (Pr * y^+(first cell))
%
%   evaluated at the wall-adjacent row. At Re_tau >= 150 that row sits at
%   y^+ < 1 (checked and reported below), well inside the sublayer where the
%   relation is exact. Nothing is fitted.
%
%   THE MODEL SIDE. The same ratio from the first cell centre,
%   T_1/(wall-to-centre distance), normalised by its own perimeter average -
%   the identical first-order form OpenFOAM's snGrad evaluates for a fixedValue
%   patch, so this is the flux the solver actually imposed, not a
%   reconstruction of it.
%
%   WHY ONE WALL IS ENOUGH. The square duct is eightfold symmetric and both the
%   DNS and the runs respect it; the four walls are the same curve. The
%   symmetry is verified numerically below rather than assumed, and the
%   departure is reported.

if nargin < 1 || isempty(tag),      tag = 'E'; end
if nargin < 2 || isempty(runRoot),  runRoot  = '//wsl.localhost/Ubuntu/home/asus/run/duct'; end
if nargin < 3 || isempty(dataRoot), dataRoot = fullfile('data','SDT_Re2000','DUCT_DATA'); end
s = figs.style();

% ---- DNS ---------------------------------------------------------------
D = dnsio.read_thermal_duct(tag, dataRoot);
I = D.I; J = D.J;
% POINT packing with y varying fastest (verified from the first two records of
% the file: z/h repeats while y/h advances), so the first index is y.
G  = @(c) reshape(D.M(:,c), I, J);
yp = G(4); zh = G(1); th = G(16);
ywall = yp(1,1);
assert(ywall < 5, 'figs:dnsWallCell', ...
    'DNS first cell at y+ = %.2f is outside the conductive sublayer', ywall);
qDNS = th(1,:) ./ (D.Pr * yp(1,:));           % local/theta_tau -> local/avg
zDNS = zh(1,:);
qDNS = qDNS ./ local_pavg(zDNS(:), qDNS(:));

% ---- model, both configurations ----------------------------------------
[z1, q1, n1] = local_wall(fullfile(runRoot, ['th_gg_'  tag]));
[z2, q2, n2] = local_wall(fullfile(runRoot, ['th_gg2_' tag]));

fprintf('\n  LOCAL NUSSELT, case %s (Re_tau = %d, Re_b = %d)\n', ...
        tag, D.Retau, round(D.Reb));
fprintf('  DNS wall-adjacent row at y+ = %.3f (conductive sublayer)\n', ywall);
fprintf('  %-14s %12s %12s %12s\n','series','corner','centre','peak');
fprintf('  %s\n', repmat('-',1,54));
local_row('DNS',          zDNS, qDNS);
local_row('1 wall group', z1,   q1);
local_row('2 wall groups',z2,   q2);
fprintf('  wall-to-wall symmetry departure: 1grp %.3f%%, 2grp %.3f%%\n', n1, n2);

R = struct('tag',tag,'Retau',D.Retau,'Reb',D.Reb, ...
           'zDNS',zDNS,'qDNS',qDNS,'z1',z1,'q1',q1,'z2',z2,'q2',q2, ...
           'sym1',n1,'sym2',n2,'ywallDNS',ywall);

% =======================================================================
h = figure('Visible','off'); ax = axes(h); hold(ax,'on'); box(ax,'on');
plot(ax, zDNS, qDNS, 'k-', 'LineWidth', s.lineWidth+0.3, ...
     'DisplayName','DNS (Modesti & Pirozzoli)');
if ~isempty(q1)
    plot(ax, z1, q1, '--', 'Color', s.colors(3,:), 'LineWidth', s.lineWidth, ...
         'DisplayName','1 wall group');
end
if ~isempty(q2)
    plot(ax, z2, q2, '-.', 'Color', s.colors(2,:), 'LineWidth', s.lineWidth, ...
         'DisplayName','2 wall groups');
end
yline(ax, 1, ':', 'Color', [.6 .6 .6], 'HandleVisibility','off');
xlim(ax,[-1 0]); xlabel(ax,'z/h   (corner at -1, wall centre at 0)');
ylabel(ax,'Nu_{local} / Nu_{avg}');
title(ax, sprintf('Local Nusselt number along one wall, Re_\\tau = %d  (Re_b = %d)', ...
      D.Retau, round(D.Reb)), 'FontWeight','normal');
legend(ax,'Location','southeast','Box','off');
grid(ax,'on'); ax.GridAlpha = 0.12;
set(findall(h,'-property','FontSize'),'FontSize',s.fontSize);
figs.save_fig(h, ['F08_local_Nu_' tag]); close(h);
end

% =========================================================================
function [zc, q, symPct] = local_wall(d)
%LOCAL_WALL  Local/average wall flux along the bottom wall of a run.
zc = []; q = []; symPct = NaN;
if ~isfolder(d), fprintf('  absent: %s\n', d); return; end
try
    s = foam.read_case(d);
catch ME
    fprintf('  unreadable %s (%s)\n', d, ME.identifier); return
end
if ~isfield(s,'T') || isempty(s.T), fprintf('  no T in %s\n', d); return; end

[yu,~,iy] = uniquetol(s.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(s.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
T = zeros(ny,nz); T(sub2ind([ny nz], iy, iz)) = s.T;

% first-order wall gradient on all four walls; the duct is [-1,1]^2
gb = T(1,:).'   ./(yu(1) + 1);
gt = T(end,:).' ./(1 - yu(end));
gl = T(:,1)     ./(zu(1) + 1);
gr = T(:,end)   ./(1 - zu(end));

% eightfold symmetry is a property of the problem, not an assumption of this
% figure: it is measured and reported, so a run that broke it would be visible
mx = max(abs(gb));
symPct = 100*max([max(abs(gt-gb)), max(abs(gl-gb)), max(abs(gr-gb))])/mx;

zc = zu(:).'; q = gb(:).';
q = q ./ local_pavg(zc(:), q(:));
% fold onto the corner-to-centre half; the two halves are the same curve
m = zc <= 0; zc = zc(m); q = q(m);
end

% -------------------------------------------------------------------------
function a = local_pavg(x, f)
%LOCAL_PAVG  Length-weighted average of f over the wall, from cell centres.
x = x(:); e = [x(1); 0.5*(x(1:end-1)+x(2:end)); x(end)];
w = diff(e);
a = sum(w.*f(:))/sum(w);
end

function local_row(name, x, f)
if isempty(f), fprintf('  %-14s %12s %12s %12s\n', name, '-','-','-'); return; end
[~,ic] = min(abs(x - min(x)));      % corner end
[~,im] = min(abs(x));               % wall centre
fprintf('  %-14s %12.4f %12.4f %12.4f\n', name, f(ic), f(im), max(f));
end

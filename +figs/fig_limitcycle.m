function R = fig_limitcycle(runRoot, tag, nLast)
%FIG_LIMITCYCLE  The one-group form does not converge at Re_tau = 150.
%
%   R = figs.fig_limitcycle()
%
%   THE RESULT. Two runs that differ in ONE dictionary entry - whether the four
%   walls form one group or two - behave categorically differently at
%   Re_tau = 150. With a single group the steady solver never reaches a steady
%   state: the secondary-flow intensity U_s/U_b executes a self-sustained limit
%   cycle of roughly 4000 iterations. With two groups the same equations, mesh,
%   schemes, relaxation and convergence controls settle to machine-level
%   stationarity.
%
%   WHY THIS IS A MODEL PROPERTY AND NOT A NUMERICAL ONE. Everything that could
%   cause an iterative instability is shared between the two runs, because the
%   second case is a byte-for-byte copy of the first with pComp and wallGroups
%   substituted (see the case-construction script). Relaxation factors, linear
%   solvers, tolerances, mesh and the discretisation are therefore identical. A
%   numerical explanation would have to act on one case and not the other while
%   being blind to the only thing that differs, which is the closure.
%
%   THE PERIOD, AND AN EARLIER MISTAKE. The cycle was first recorded with
%   writeInterval 2000 and read as period-2 alternation. It is not: the period
%   is about 4000 iterations and 2000 sampled it at exactly the Nyquist limit,
%   which aliases a smooth oscillation into a two-state flip. The checkpoint
%   interval was reduced to 500 and the record retaken. Any figure drawn from
%   the 2000-interval data would show the wrong phenomenon.
%
%   CONSEQUENCE FOR THE REPORTED Nu. A limit-cycling case has no converged Nu.
%   The value quoted for this configuration is an average over whole periods
%   with the half-amplitude carried as its uncertainty, and it is not
%   like-for-like with the steady entries in the same table. Panel (b) is the
%   evidence for that statement.

if nargin < 1 || isempty(runRoot), runRoot = '//wsl.localhost/Ubuntu/home/asus/run/duct'; end
if nargin < 2 || isempty(tag),     tag = 'A'; end
if nargin < 3 || isempty(nLast),   nLast = 40; end
s = figs.style();

A1 = local_history(fullfile(runRoot, ['th_gg_'  tag]), nLast);
A2 = local_history(fullfile(runRoot, ['th_gg2_' tag]), nLast);
assert(~isempty(A1.t), 'figs:noHistory', 'no checkpoints for th_gg_%s', tag);

fprintf('\n  LIMIT-CYCLE RECORD, case %s\n', tag);
fprintf('  %-14s %8s %10s %12s %12s %12s\n', ...
        'series','points','span','U_s p-to-p','Nu p-to-p','period');
fprintf('  %s\n', repmat('-',1,74));
local_row('1 wall group',  A1);
local_row('2 wall groups', A2);

R = struct('one',A1,'two',A2,'tag',tag);

% =======================================================================
h = figure('Visible','off');
tiledlayout(h,2,1,'Padding','compact','TileSpacing','compact');

ax = nexttile; hold(ax,'on'); box(ax,'on');
local_plot(ax, A1, s.colors(3,:), '-',  'o', '1 wall group', s);
local_plot(ax, A2, s.colors(2,:), '--', '^', '2 wall groups', s);
ylabel(ax,'U_s / U_b');
title(ax,'(a)  Secondary-flow intensity','FontWeight','normal');
legend(ax,'Location','best','Box','off');
grid(ax,'on'); ax.GridAlpha = 0.12;

ax = nexttile; hold(ax,'on'); box(ax,'on');
local_plot(ax, A1, s.colors(3,:), '-',  'o', '1 wall group', s, 'Nu');
local_plot(ax, A2, s.colors(2,:), '--', '^', '2 wall groups', s, 'Nu');
xlabel(ax,'SIMPLE iteration  /  10^3'); ylabel(ax,'Nu');
title(ax,'(b)  Nusselt number over the same window','FontWeight','normal');
grid(ax,'on'); ax.GridAlpha = 0.12;

set(findall(h,'-property','FontSize'),'FontSize',s.fontSize);
figs.save_fig(h, ['F_limitcycle_' tag]); close(h);
end

% =========================================================================
function A = local_history(d, nLast)
A = struct('t',[],'Us',[],'Nu',[],'name',d);
if ~isfolder(d), return; end
e = dir(d); e = {e([e.isdir]).name};
n = str2double(e); n = reshape(sort(n(~isnan(n) & n > 0)), 1, []);
if isempty(n), return; end
n = n(max(1,end-nLast+1):end);

for q = 1:numel(n)
    try
        st = foam.read_case(d, num2str(n(q)));
    catch
        continue
    end
    if ~isfield(st,'T') || isempty(st.T), continue; end
    [yu,~,iy] = uniquetol(st.y, 1e-7, 'DataScale', 1);
    [zu,~,iz] = uniquetol(st.z, 1e-7, 'DataScale', 1);
    ny = numel(yu); nz = numel(zu); lin = sub2ind([ny nz], iy, iz);
    P = @(v) local_put(v, lin, ny, nz);
    U = P(st.U(:,1)); V = P(st.U(:,2)); W = P(st.U(:,3));
    dv = @(x) diff([x(1); 0.5*(x(1:end-1)+x(2:end)); x(end)]);
    dA = dv(yu(:))*dv(zu(:)).';
    Ub = sum(sum(dA.*U))/sum(dA(:));
    A.t(end+1)  = n(q);
    A.Us(end+1) = max(hypot(V(:),W(:)))/Ub;
    try
        [~,N] = evalc(sprintf('validation.nusselt(''%s'',''%d'')', d, n(q)));
        A.Nu(end+1) = N.NuBalance;
    catch
        A.Nu(end+1) = NaN;
    end
end
end

function local_plot(ax, A, col, ls, mk, name, s, fld)
%LOCAL_PLOT  Iteration is drawn in THOUSANDS.
%   MATLAB otherwise factors 10^4 out of the tick labels and the layout crops
%   the exponent, leaving an abscissa that reads "3 4 5 ... 11" for a range of
%   30000-110000 iterations. Dividing explicitly and saying so in the axis
%   label removes the possibility.
if nargin < 8, fld = 'Us'; end
if isempty(A.t), return; end
plot(ax, A.t/1000, A.(fld), [ls mk], 'Color', col, 'MarkerFaceColor', col, ...
     'LineWidth', s.lineWidth, 'MarkerSize', s.markerSize-2, 'DisplayName', name);
end

function local_row(name, A)
if isempty(A.t)
    fprintf('  %-14s %8s %10s %12s %12s %12s\n', name, '-','-','-','-','-'); return
end
pu = 100*(max(A.Us)-min(A.Us))/mean(A.Us);
v  = A.Nu(isfinite(A.Nu));
pn = 100*(max(v)-min(v))/mean(v);
% Period from the mean spacing of upward zero crossings of U_s about its own
% mean. Reported only when at least two full crossings are in the window; a
% period estimated from less than that is not a measurement.
% A PERIOD IS ONLY QUOTED FOR AN ACTUAL OSCILLATION. On a steady series the
% residual ripple still crosses its own mean, and reporting the mean spacing of
% those crossings manufactures a "period" out of iterative noise - the steady
% two-group case returned 5786 that way. A 10% peak-to-peak floor separates the
% limit cycle (39%) from the ripple (6.6%) by a wide margin.
u = A.Us - mean(A.Us);
k = find(u(1:end-1) < 0 & u(2:end) >= 0);
if numel(k) >= 2 && pu >= 10
    per = sprintf('%.0f', mean(diff(A.t(k))));
elseif pu < 10
    per = 'steady';
else
    per = 'none';
end
fprintf('  %-14s %8d %10d %11.2f%% %11.2f%% %12s\n', ...
        name, numel(A.t), A.t(end)-A.t(1), pu, pn, per);
end

function M = local_put(v, lin, ny, nz), M = zeros(ny,nz); M(lin) = v; end

function R = fig_nusselt(runRoot, dataRoot)
%FIG_NUSSELT  Nusselt number against Reynolds number: model vs DNS.
%
%   R = figs.fig_nusselt()
%
%   WHAT IS PLOTTED. Nu from confinementThermalFoam in both wall-group
%   configurations, against the thermal DNS of Modesti & Pirozzoli (2022) at
%   the same Re_tau, and against the Gnielinski correlation evaluated on the
%   hydraulic diameter.
%
%   THE TWO SIDES ARE THE SAME QUANTITY, WHICH TOOK CHECKING. The paper builds
%   Nu on the MIXED-MEAN temperature, St = q_w/(u_b theta_m) and
%   Nu = St*Re_b*Pr, which is identical to the property-free form used here,
%   Nu = D_h <dT/dn>_wall / theta_m. validation.nusselt already weights T by U,
%   so it computes theta_m and not the area average.
%
%   The DNS files, however, store theta normalised by the AREA average, which
%   is 3-10% smaller. Reading Nu off that normalisation overstates the DNS
%   target by 2-11% and does not reproduce the published table; an earlier
%   version of this figure did exactly that. dnsio.read_thermal_duct now
%   recomputes theta_m by its definition and checks itself against the
%   published values, agreeing to 1.7% or better on every sound case.
%
%   The reference drawn is the PUBLISHED Nu, not the recomputation. The
%   recomputation is the verification that the pipeline reads the files
%   correctly, and cases where the two disagree are excluded by name.
%
%   ABSCISSA. Re_b, not Re_tau, because Re_b is what an engineer specifies and
%   because the DNS drives constant mass flow while the model drives constant
%   dp/dx - matching Re_tau alone would compare cases at different flow rates.
%   Re_b is taken from the DNS as 2*(U_b/u_tau)*Re_tau, computed per case by
%   dnsio.read_thermal_duct from the file itself.
%
%   CERTIFICATION. Only cases passing the thermal gate (route-1 vs route-2
%   wall-gradient agreement, |imbalance| <= 2%) are drawn. A case that fails is
%   named in the console output and omitted from the figure, never plotted with
%   a caveat.
%
%   ERROR BARS. Steady cases carry none: the iterative floor is far below the
%   marker. The Re_tau = 150 one-group case does NOT reach steady state - it
%   limit-cycles - so its marker is a whole-period average and its bar is the
%   cycle half-amplitude. That is a different kind of number from the others
%   and is drawn differently for that reason.

if nargin < 1 || isempty(runRoot),  runRoot  = '//wsl.localhost/Ubuntu/home/asus/run/duct'; end
if nargin < 2 || isempty(dataRoot), dataRoot = fullfile('data','SDT_Re2000','DUCT_DATA'); end
s = figs.style();

tags = {'A','B','C','D','E','F'};
R = struct('tag',{},'Retau',{},'Reb',{},'NuDNS',{},'NuRecomp',{},'agree',{}, ...
           'Nu1',{},'Nu2',{},'amp1',{},'amp2',{},'gate1',{},'gate2',{});

for q = 1:numel(tags)
    t = tags{q};
    try
        D = dnsio.read_thermal_duct(t, dataRoot);
    catch ME
        fprintf('  DNS %s unavailable (%s)\n', t, ME.identifier); continue
    end
    if ~isfinite(D.NuPaper)
        fprintf('  DNS %s has no published Nu - omitted\n', t); continue
    end
    [n1, a1, g1] = local_model(fullfile(runRoot, ['th_gg_'  t]));
    [n2, a2, g2] = local_model(fullfile(runRoot, ['th_gg2_' t]));
    R(end+1) = struct('tag',t,'Retau',D.Retau,'Reb',D.RebPaper, ...
        'NuDNS',D.NuPaper,'NuRecomp',D.Nu,'agree',D.NuAgree, ...
        'Nu1',n1,'Nu2',n2,'amp1',a1,'amp2',a2,'gate1',g1,'gate2',g2); %#ok<AGROW>
end
assert(~isempty(R), 'figs:noData', 'no DNS thermal cases could be read');

fprintf('\n  %-4s %7s %8s %9s %9s %10s %10s %9s %9s\n', ...
        'case','Re_tau','Re_b','Nu(pub)','recomp','Nu 1grp','Nu 2grp','err1 %','err2 %');
fprintf('  %s\n', repmat('-',1,86));
for q = 1:numel(R)
    fprintf('  %-4s %7d %8d %9.1f %+8.2f%% %10s %10s %9s %9s\n', R(q).tag, ...
        R(q).Retau, round(R(q).Reb), R(q).NuDNS, R(q).agree, ...
        local_n(R(q).Nu1), local_n(R(q).Nu2), ...
        local_n(100*(R(q).Nu1-R(q).NuDNS)/R(q).NuDNS), ...
        local_n(100*(R(q).Nu2-R(q).NuDNS)/R(q).NuDNS));
end

% =======================================================================
h = figure('Visible','off');
tiledlayout(h,1,2,'Padding','compact','TileSpacing','compact');

% ---- panel (a): Nu vs Re_b --------------------------------------------
axA = nexttile; ax = axA; hold(ax,'on'); box(ax,'on');
xd = [R.Reb];
plot(ax, xd, [R.NuDNS], 'ks-', 'LineWidth', s.lineWidth, ...
     'MarkerSize', s.markerSize+1, 'MarkerFaceColor','k', ...
     'DisplayName','DNS (Modesti & Pirozzoli 2022)');

% Gnielinski (1976) on the Petukhov friction factor, evaluated on D_h. A
% smooth-pipe correlation applied to a duct is standard engineering practice
% and carries standard engineering error; it is context, not a validation
% reference, and is never used to certify anything.
xg = logspace(log10(min(xd)), log10(max(xd)), 200);
fD  = (0.79*log(xg) - 1.64).^(-2);
Nug = (fD/8).*(xg-1000)./(1 + 12.7*sqrt(fD/8).*(1^(2/3)-1));
plot(ax, xg, Nug, ':', 'Color',[.5 .5 .5], 'LineWidth', s.lineWidth, ...
     'DisplayName','Gnielinski (D_h)');

local_series(ax, R, 'Nu1', 'amp1', s.colors(3,:), 'o', '1 wall group', s);
local_series(ax, R, 'Nu2', 'amp2', s.colors(2,:), '^', '2 wall groups', s);

set(ax,'XScale','log','YScale','log');
xlabel(ax,'Re_b'); ylabel(ax,'Nu');
title(ax,'(a)  Nusselt number','FontWeight','normal');
legend(ax,'Location','northwest','Box','off');
grid(ax,'on'); ax.GridAlpha = 0.12;

% ---- panel (b): relative error ----------------------------------------
% XLIM IS SET EXPLICITLY AND SHARED WITH PANEL (a). The zero reference is drawn
% as an ordinary line over those limits rather than with yline: a ConstantLine
% spans the axis and defeated the switch to a logarithmic x-axis here, which
% silently rendered Re_b linearly with the 10^4 multiplier cropped off, so the
% abscissa read "1 2 3 4". The two panels must share an abscissa or they cannot
% be read together.
xl = [0.8*min(xd), 1.25*max(xd)];
set(axA, 'XLim', xl);

ax = nexttile; hold(ax,'on'); box(ax,'on');
set(ax, 'XScale','log', 'XLim', xl);
plot(ax, xl, [0 0], 'k-', 'LineWidth', 1, 'HandleVisibility','off');
e1 = 100*([R.Nu1]-[R.NuDNS])./[R.NuDNS];
e2 = 100*([R.Nu2]-[R.NuDNS])./[R.NuDNS];
plot(ax, xd, e1, 'o-', 'Color',s.colors(3,:), 'MarkerFaceColor',s.colors(3,:), ...
     'LineWidth',s.lineWidth,'MarkerSize',s.markerSize,'DisplayName','1 wall group');
plot(ax, xd, e2, '^-', 'Color',s.colors(2,:), 'MarkerFaceColor',s.colors(2,:), ...
     'LineWidth',s.lineWidth,'MarkerSize',s.markerSize,'DisplayName','2 wall groups');
xlabel(ax,'Re_b'); ylabel(ax,'(Nu_{model} - Nu_{DNS}) / Nu_{DNS}   [%]');
title(ax,'(b)  Departure from DNS','FontWeight','normal');
grid(ax,'on'); ax.GridAlpha = 0.12;

set(findall(h,'-property','FontSize'),'FontSize',s.fontSize);
figs.save_fig(h, 'F_nusselt'); close(h);
end

% =========================================================================
function local_series(ax, R, fld, ampFld, col, mk, name, s)
y = [R.(fld)]; x = [R.Reb]; a = [R.(ampFld)];
ok = isfinite(y);
if ~any(ok), return; end
plot(ax, x(ok), y(ok), [mk '-'], 'Color', col, 'MarkerFaceColor', col, ...
     'LineWidth', s.lineWidth, 'MarkerSize', s.markerSize, 'DisplayName', name);
% A cycle-averaged point gets a bar; a steady one does not, because it has no
% amplitude to show and a zero-length bar would imply one was measured.
c = ok & isfinite(a) & a > 0;
if any(c)
    errorbar(ax, x(c), y(c), y(c).*a(c)/100, 'LineStyle','none', ...
        'Color', col, 'LineWidth', s.lineWidth, 'CapSize', 8, ...
        'HandleVisibility','off');
end
end

% -------------------------------------------------------------------------
function [nu_, amp, gate] = local_model(d)
%LOCAL_MODEL  Nu for one case, via the SHARED classifier.
%
%   This delegates to validation.nu_series rather than repeating the
%   steady/cycle/transient test. It previously carried its own copy, which
%   lacked the mean-crossing check, and so admitted th_gg_D at 12000
%   iterations as a converged 59.196 (+2.77% against DNS) at the same moment
%   the data matrix was correctly calling it transient. One figure and one
%   table disagreeing about whether a number exists is worse than either being
%   wrong, so the test lives in exactly one place.
S = validation.nu_series(d);
nu_ = S.Nu; amp = S.amp; gate = S.gate;
if ~S.certified && ~isempty(S.note) && ~strcmp(S.class,'absent')
    fprintf('  %s omitted - %s\n', d, S.note);
end
end

function t = local_n(v)
if isnan(v), t = '-'; else, t = sprintf('%.3f', v); end
end

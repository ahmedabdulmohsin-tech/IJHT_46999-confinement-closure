function [h, T] = fig_vwstress(runRoot, opts)
%FIG_VWSTRESS  The secondary shear stress v'w', and why the term damps it.
%
%   [h, T] = figs.fig_vwstress()
%
%   THIS FIGURE OWNS A LIMITATION RATHER THAN HIDING IT.
%
%   v'w' is the stress that drives secondary flow of the second kind. The
%   blocking term acts on it as a PURE LINEAR SINK: with an axis-aligned wall
%   normal the operator's 23 component reduces exactly to
%
%       bracket_23 = R_23     =>     phi_B,23 = - C_B Lambda (eps/k) R_23
%
%   and since C_B, Lambda and eps/k are all positive, no choice of (C_B, p, n)
%   can reverse its sign. Damping v'w' is what kinematic blocking of both
%   cross-plane components should do; the term is mismatched to this quantity
%   by construction, not mis-tuned.
%
%   MEASURED CONSEQUENCE, on CERTIFIED runs (Step A, all inside the 2% exact
%   force-balance gate). At a fixed C_B = 5.0, varying ONLY the wall-group
%   structure - which is the paper's actual claim:
%
%       one group   |v'w'| = 0.2447  ( +6.8% vs DNS)   |R22-R33| = 1.7538
%       two groups  |v'w'| = 0.1358  (-40.7% vs DNS)   |R22-R33| = 1.7501
%       DNS                  0.2292                                1.8095
%
%   The per-wall composition cuts v'w' by 44.5% while leaving the normal-stress
%   anisotropy unchanged to 0.21%. It therefore moves v'w' AWAY from DNS: the
%   single-group form was already close (+6.8%), and the composition overshoots
%   the correction to -40.7%. THIS FIGURE REPORTS A DEGRADATION, and that is the
%   certified result the paper leads with.
%
%   WHY, EXACTLY. For an in-plane direction n = (0, c, s) the 23 component of
%   the blocking bracket expands to
%
%       bracket_23 = R_23 + c s [ (R_22 + R_33) - 0.5 R_nn ]
%
%   At c = 1, s = 0 this is R_23 and the sink above is exact. At the diagonal,
%   c = s = 1/sqrt(2), it becomes 0.75 R_23 + 0.375 (R_22 + R_33), whose second
%   term is strictly positive and independent of R_23. Since |v'w'| is orders of
%   magnitude smaller than v'^2 + w'^2, even a small tilt of grad(alpha) makes
%   phi_B,23 sign-definite regardless of R_23, and where R_23 < 0 the term is
%   locally a SOURCE.
%
%   Measured on the certified fields at C_B = 2.038 (t4_sink):
%       1 group   sink in 55.1% of cells (28.1% by area); 55.4% of |phi_B,23|
%                 acts as a source. Compliance falls monotonically with
%                 direction: 80.2% at |sin 2theta| < 0.05 down to 0.00% above
%                 0.80.
%       2 groups  sink in 88.0% of cells (84.9% by area); 1.8% source.
%
%   The two-group construction gives each group an alpha that depends on ONE
%   coordinate, so its direction stays near axis-aligned and |sin 2theta| never
%   exceeds 0.5. The single-group alpha has corner-rounded level sets whose
%   gradient sweeps the full 45 degrees. So the composition's operative role is
%   to preserve the alignment on which the sink property depends - which is why
%   the one-group curve in the fourth panel climbs with C_B (phi_B is
%   proportional to C_B, so raising it amplifies the spurious corner source)
%   while the two-group curve is flat.
%
%   SUPERSEDES F05. The earlier F05_secondary figure showed the opposite sign -
%   a secondary-flow WIN - because it came from solver1d2d/duct_rsm.m, which
%   over-predicts |v'w'| by 49.9% against the certified OpenFOAM duct on the
%   SAME base model (SSG: 0.1412 vs 0.0942), and which has no EB-RSM branch at
%   all so it cannot even express the configuration the paper reports. F05 is
%   dropped; the two must never appear together.

if nargin < 1 || isempty(runRoot)
    runRoot = '//wsl.localhost/Ubuntu/home/asus/run/duct';
end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'tRequired'), opts.tRequired = 8000; end
if ~isfield(opts,'CBhat'),     opts.CBhat = 2.038;    end

s = figs.style();

D = dnsio.load_case('SD_Re1000');
n = round(sqrt(numel(D.y)));
[YD, ZD, RD] = local_dnsgrid(D, n);
vwD = RD(:,:,6);
ii  = 3:n-2;
pkD = max(abs(reshape(vwD(ii,ii),[],1)));

% ---- C_B series: v'w' peak AND anisotropy peak, same runs --------------
% C_B = 0 IS NOT ON THIS CURVE. With a single wall group the closure reduces
% identically to EB-RSM at C_B = 5, so C_B = 0 does not switch off an added
% term - it deletes EB-RSM's own near-wall redistribution. It is not a member of
% the family this curve traces, and including it bent the axis to negative C_B
% to accommodate a point that models nothing. Removed 2026-08-17, same reason it
% was removed from figs.fig_anisotropy.
series = {'cb_1p274',1.274; 'calib2',2.038; 'cb_3p2',3.2; ...
          'cb_5p0',5.0; 'cb_6p5',6.5; 'cb_8p152',8.152};
CB = []; vw = []; an = [];
for i = 1:size(series,1)
    r = local_read(runRoot, series{i,1}, opts.tRequired);
    if isempty(r), continue; end
    [p6, p23] = local_peaks(r);
    CB(end+1,1) = series{i,2};  vw(end+1,1) = p6;  an(end+1,1) = p23; %#ok<AGROW>
end
T = table(CB, vw, an, 'VariableNames', {'CB','vwPeak','anisoPeak'});

% The one-group series. It used to be a single point at C_B = 5, which could
% only be drawn as a marker; the calibrated-C_B one-group case now exists and is
% certified (imbalance +0.117%), so the structural gap is measured at TWO
% coefficients rather than asserted from one.
series1 = {'t2_duct_1grp_cb2038',2.038; 'reduce',5.0};
CB1 = []; vw1 = [];
for i = 1:size(series1,1)
    r = local_read(runRoot, series1{i,1}, opts.tRequired);
    if isempty(r), continue; end
    CB1(end+1,1) = series1{i,2};  vw1(end+1,1) = local_peaks(r); %#ok<AGROW>
end

h = figure('Position',[60 60 880 700]);
tiledlayout(2,2,'Padding','compact','TileSpacing','compact');

lim = max(abs(vwD(:)));
lev = linspace(-lim, lim, 21);
% See fig_anisotropy: C_B = 0 deletes EB-RSM's own near-wall redistribution
% rather than switching off an added term, so it is labelled accordingly.
% Short labels only. "C_B = 0 (EB-RSM wall term deleted)" is wider than a tile
% and was clipped at the LEFT edge, losing the "C_B". The peak goes on a second
% title line rather than being appended to the same one.
%
% THE CONTOURS SHOW THE ABLATION PAIR, not the a priori configuration. This
% figure's claim is that the multi-wall COMPOSITION degrades v'w', which is a
% statement about one group versus two at the SAME C_B = 5. Drawing the a priori
% C_B = 2.038 case here instead (as it once did) showed neither half of that
% pair and labelled the weakest configuration "present".
panels = {'DNS','' ; 'present (1 group, C_B = 5)','reduce' ; ...
          'present (2 groups, C_B = 5)','cb_5p0'};
for i = 1:3
    nexttile
    if i == 1
        Yp = YD; Zp = ZD; Ap = vwD;
    else
        r = local_read(runRoot, panels{i,2}, opts.tRequired);
        assert(~isempty(r), 'figs:missingCase', ...
            'Case "%s" unavailable at t = %d.', panels{i,2}, opts.tRequired);
        [Yp, Zp, Ap] = local_modelgrid(r);
        m = Yp(:,1) <= 0;  q = Zp(1,:) <= 0;
        Yp = Yp(m,q); Zp = Zp(m,q); Ap = Ap(m,q);
    end
    contourf(Zp, Yp, Ap, lev, 'LineColor','none');
    clim([-lim lim]);  axis image
    xlim([-1 0]); ylim([-1 0]);
    xticks(-1:0.25:0); yticks(-1:0.25:0);
    xlabel('z / h');  ylabel('y / h');
    title({panels{i,1}, sprintf('peak %.3f', max(abs(Ap(:))))}, ...
          'FontWeight','normal','FontSize',s.fontSize-1);
    set(gca,'FontSize',s.fontSize-1);
    if i == 3
        cb = colorbar;  cb.Label.String = 'v''w''';
        cb.Label.FontSize = s.fontSize-1;
    end
end

% ---- what actually controls v'w' --------------------------------------
% C_B barely moves it; the wall-group structure halves it. Both are drawn on
% one axis so the comparison is unavoidable.
nexttile; hold on
plot(T.CB, T.vwPeak/pkD, '-s', 'Color', s.colors(3,:), ...
     'LineWidth', s.lineWidth, 'MarkerSize', s.markerSize, ...
     'MarkerFaceColor', s.colors(3,:), 'DisplayName','2 wall groups');

% The one-group series at the SAME coefficients: the structural gap. Drawn as a
% line now that two certified points exist, so the reader can see the gap holds
% across C_B rather than inferring it from a single marker.
if ~isempty(CB1)
    plot(CB1, vw1/pkD, '-^', 'Color', s.colors(2,:), 'MarkerSize', s.markerSize+2, ...
         'MarkerFaceColor', s.colors(2,:), 'LineWidth', s.lineWidth, ...
         'DisplayName','1 wall group');
    % Vertical connectors at every C_B where both configurations certify, each
    % labelled with the gap at that fixed coefficient.
    for q = 1:numel(CB1)
        iq = find(abs(T.CB - CB1(q)) < 1e-6, 1);
        if isempty(iq), continue; end
        plot(CB1([q q]), [T.vwPeak(iq) vw1(q)]/pkD, ':', 'Color', s.colors(2,:), ...
             'LineWidth', s.lineWidth, 'HandleVisibility','off');
        text(CB1(q)-0.15, 0.5*(T.vwPeak(iq)+vw1(q))/pkD, ...
             sprintf('%+.0f%%', 100*(vw1(q)-T.vwPeak(iq))/T.vwPeak(iq)), ...
             'Color', s.colors(2,:), 'FontSize', s.fontSize-3, ...
             'HorizontalAlignment','right', 'VerticalAlignment','middle');
    end
end
% Explicit limits with headroom on both sides, so neither the annotations above
% nor the "calibrated" xline label depends on auto-ranging. The axis starts at 0
% because C_B = 0 is no longer plotted (see the series comment).
xlim([0, max([T.CB(:); CB1(:); 5]) + 0.6]);
yline(1, 'k-', 'LineWidth', 1.0, 'Label','DNS', ...
      'LabelHorizontalAlignment','left', 'FontSize', s.fontSize-2, ...
      'HandleVisibility','off');
xline(opts.CBhat, '-', 'Color', s.colors(5,:), 'LineWidth', s.lineWidth, ...
      'Label','calibrated', 'LabelOrientation','horizontal', ...
      'LabelVerticalAlignment','bottom', 'FontSize', s.fontSize-3, ...
      'HandleVisibility','off');
xlabel('C_B');  ylabel('|v''w''| / DNS peak');
ylim([0 1.4]);
% TITLE CORRECTED 2026-08-17. It read "v'w' is set by wall-group structure, not
% C_B", which the panel itself now refutes: with the second certified one-group
% point available, the one-group curve climbs from 0.68 to 1.05 of the DNS peak
% as C_B goes 2.038 -> 5, so C_B has large leverage THERE. It is the two-group
% curve that is flat. The gap between them widens from +10% to +81%.
%
% That asymmetry is the mechanism, not a curiosity: phi_B is proportional to
% C_B, and the one-group configuration produces a spurious v'w' SOURCE in the
% corner because its single alpha field has corner-rounded level sets whose
% gradient rotates through 45 degrees, where the blocking bracket stops being
% proportional to R_23. Raising C_B amplifies that source. The two-group
% configuration keeps each group's direction axis-aligned and has no such term
% to amplify, which is why it is flat.
title({'C_B moves v''w'' only with 1 wall group', ...
       'the 2-group curve is flat'}, ...
      'FontWeight','normal','FontSize',s.fontSize-1);
% The legend sat at 'south', over the "calibrated" xline label, and 'northwest'
% covered the DNS line's own label. The lower-right block is empty for both
% curves across the whole range, so it goes there.
legend('Location','southeast', 'FontSize', s.fontSize-3);
box on; grid on; set(gca,'FontSize',s.fontSize-1,'Layer','top');

figs.save_fig(h, 'F_vwstress');
end

% =========================================================================
function r = local_read(runRoot, name, ~)
%LOCAL_READ  Convergence-gated, not iteration-gated. See figs.read_certified.
[r, info] = figs.read_certified(runRoot, name);
if ~info.ok
    warning('figs:notConverged', ...
        'fig_vwstress: dropping "%s" - %s', name, info.reason);
end
end

function [pvw, pan] = local_peaks(r)
[Y, Z, ~, R] = local_modelgrid(r);
a = find(Y(:,1) <= 0);  b = find(Z(1,:) <= 0);
a = a(3:end);  b = b(3:end);
V = R(:,:,6);  A = R(:,:,2) - R(:,:,3);
Vq = V(a,b);   Aq = A(a,b);
pvw = max(abs(Vq(:)));
pan = max(abs(Aq(:)));
end

function [Y, Z, VW, R] = local_modelgrid(r)
[yu,~,iy] = uniquetol(r.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(r.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
Y = zeros(ny,nz); Z = Y;
Y(lin) = r.y;  Z(lin) = r.z;
R = zeros(ny,nz,6);
for m = 1:6, T = zeros(ny,nz); T(lin) = r.R(:,m); R(:,:,m) = T; end
VW = R(:,:,6);
end

function [Y, Z, R] = local_dnsgrid(D, n)
Y = reshape(D.y, n, n);  Z = reshape(D.z, n, n);
R = reshape(D.R, n, n, 6);
if abs(Y(1,1) - Y(2,1)) < 1e-12
    Y = Y.'; Z = Z.'; R = permute(R, [2 1 3]);
end
end

function [h, T] = fig_anisotropy(runRoot, opts)
%FIG_ANISOTROPY  Cross-plane normal-stress anisotropy: the term creates it.
%
%   [h, T] = figs.fig_anisotropy()
%
%   (R22 - R33) is the quantity the confinement blocking term is supposed to
%   generate. Contours over the duct quadrant on a SHARED colour scale.
%
%   FOUR PANELS, AND WHY THESE FOUR (corrected 2026-08-17):
%     DNS                          Pirozzoli et al. (2018) JFM 840:631-655
%     EB-RSM intact                the correct baseline
%     present, 1 group, C_B=5      the inherited coefficient, no composition
%     present, 2 groups, C_B=5     the contribution
%   Only the last pair differs in ONE thing - the wall-group structure - so
%   only that pair licenses a statement about the multi-wall composition. The
%   earlier version of this figure drew C_B = 0 as though it were the term
%   switched off; it is not (see the panel comment below), and it has been
%   removed rather than relabelled.
%
%   Panel captions are generated from each case's own turbulenceProperties, so
%   a caption cannot disagree with the field plotted beneath it.
%
%   THE C_B-RECOVERY CURVE WAS REMOVED 2026-08-13. It plotted the recovered
%   fraction of the DNS peak against C_B, and needed at least four certified
%   C_B points; only the calibrated one is certified (cb_1p274, cb_3p2, cb_6p5
%   and cb_8p152 are all still at t = 8000, and certifying them would cost
%   about 160000 iterations on a sweep whose premise - that C_B is the
%   interesting free parameter - has been withdrawn). The contour comparison
%   alone carries the result, which is what this figure is for.
%
%   Note also what the removed panel used to assert: that the multi-wall
%   composition does not control anisotropy. That remains TRUE and is now
%   measured on certified runs - at fixed C_B = 5, one group gives 1.7538 and
%   two groups 1.7501, a 0.21% difference. It is stated in the text and in
%   figs.fig_vwstress rather than drawn here.
%
%   The k-omega SST value is drawn as a line at exactly zero, not omitted: a
%   linear eddy-viscosity model has R11 = 2k/3 in developed duct flow and
%   cannot produce this quantity at all. That is a structural statement about
%   the constitutive relation, and it is the reason a second-moment closure is
%   needed here.

if nargin < 1 || isempty(runRoot)
    runRoot = '//wsl.localhost/Ubuntu/home/asus/run/duct';
end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'tRequired'), opts.tRequired = 8000; end
if ~isfield(opts,'CBhat'),     opts.CBhat = 5.0;      end

s = figs.style();

% ---- DNS reference ----------------------------------------------------
D = dnsio.load_case('SD_Re1000');
n = round(sqrt(numel(D.y)));
[YD, ZD, RD] = local_dnsgrid(D, n);
aD = RD(:,:,2) - RD(:,:,3);
ii = 3:n-2;
qD = max(abs(reshape(aD(ii,ii),[],1)));

% ---- the three certified cases this figure draws -----------------------
% No C_B sweep is collected: the recovery curve is gone (see the header), so
% only the cases actually plotted are read, and each must be certified.
T = table();

% k-omega SST: exactly zero, and that is the point. Reported in the text.
sst = local_read(runRoot, 'kOmegaSST', opts.tRequired);
sstFrac = 0;
if ~isempty(sst), sstFrac = local_peak(sst)/qD; end
T.sstFracDNS = sstFrac;

% 1 x 3. The contour panels are square (the quadrant is square) and
% `axis image` fits them to the SHORTER tile dimension, so they are given a
% row of their own rather than a 2x2 grid with an empty fourth tile.
% 2 x 2 with loose spacing and room for TWO-LINE titles. Four panels now, not
% three: the a priori C_B = 2.038 configuration used to appear alone as
% "present", which showed the reader the WEAKEST configuration as though it
% were the model. The contribution is the two-group C_B = 5 configuration, so
% both are drawn and both are labelled for what they are.
h = figure('Position',[40 40 1180 780]);
tl = tiledlayout(2,2,'Padding','loose','TileSpacing','loose');

% ---- contour panels, shared scale -------------------------------------
lim  = max(abs(aD(:)));
lev  = linspace(-lim, lim, 21);
% C_B = 0 IS NOT DRAWN, AND MUST NOT BE.
% The blocking term reuses EB-RSM's near-wall redistribution bracket and only
% replaces its coefficient 5(1-alpha^3) with C_B*Lambda; for a SINGLE wall
% group the two coincide identically at C_B = 5 (tests/test_ebrsm_reduction.m).
% Setting C_B = 0 therefore does not "switch off the new term" - it deletes
% EB-RSM's own near-wall redistribution, which no one proposes as a model. A
% panel showing it invites exactly the misreading that it is the baseline, so
% the case `base` was removed from this figure.
%
% The baseline that IS correct is EB-RSM intact, and the pair that isolates the
% contribution is one wall group vs two AT THE SAME C_B. Those are the four
% panels below, and they are the same four configurations decomposed in the
% anisotropy audit, so figure and table cannot disagree.
%
% LABELS ARE READ FROM EACH CASE'S OWN constant/turbulenceProperties, never
% hardcoded. A hardcoded label is how a panel came to be captioned
% "2-group, C_B = 5" while showing something else: the string and the data had
% no mechanical connection. Now they do, and a relabelling error cannot recur.
% COEFFICIENT. These panels are drawn at C_B = 5, the value inherited from
% EB-RSM, because that is the coefficient every other certified result in this
% work uses. They previously used the a priori C_B = 2.038 pair
% (t2_duct_1grp_cb2038 and calib2); that value has been withdrawn, and leaving
% it here would have put one figure on a different coefficient from the rest,
% which is how a reader concludes two figures disagree when they are simply
% not the same model. The C_B = 5 pair is also far better converged - force
% balance +0.132% and +0.050% against calib2's +1.613%.
panels = {'DNS (Pirozzoli 2018)',   []
          'EB-RSM intact',          'EBRSM'
          '',                       'reduce'
          '',                       'cb_5p0'};
for i = 1:4
    nexttile
    if i == 1
        Yp = YD; Zp = ZD; Ap = aD;
        lab = panels(i,1);
    else
        r = local_read(runRoot, panels{i,2}, opts.tRequired);
        assert(~isempty(r), 'figs:missingCase', ...
            ['Case "%s" is not certified. This figure draws only certified ' ...
             'cases; it does not fall back to an uncertified one.'], panels{i,2});
        [Yp, Zp, Ap] = local_modelgrid(r);
        m = Yp(:,1) <= 0;  q = Zp(1,:) <= 0;
        Yp = Yp(m,q); Zp = Zp(m,q); Ap = Ap(m,q);
        lab = panels(i,1);
        if isempty(panels{i,1}), lab = local_label(runRoot, panels{i,2}); end
    end
    contourf(Zp, Yp, Ap, lev, 'LineColor','none');
    clim([-lim lim]);
    axis image
    xlim([-1 0]); ylim([-1 0]);
    xticks(-1:0.25:0); yticks(-1:0.25:0);
    xlabel('z / h');  ylabel('y / h');
    title([lab(:); {sprintf('peak %.3f', max(abs(Ap(:))))}], ...
          'FontWeight','normal','FontSize',s.fontSize-1);
    set(gca,'FontSize',s.fontSize-1);
    if i == 4
        % Give the colorbar its own strip in the layout. Attached to the last
        % axes it was clipped at the figure edge, taking its label with it.
        cb = colorbar;
        cb.Layout.Tile = 'east';
        cb.Label.String = 'R_{22} - R_{33}';
        cb.Label.FontSize = s.fontSize-1;
    end
end

% The recovery-vs-C_B panel that stood here has been removed; see the header.
% The k-omega SST number it carried is still worth stating, so it is returned
% in T and reported to the console rather than silently dropped: a linear
% eddy-viscosity model gives R_11 = 2k/3 and R_23 = 0 in developed duct flow,
% so its recovered fraction is identically zero for structural reasons.
fprintf(['F_anisotropy: recovered fraction of the DNS peak - ' ...
         'k-omega SST %.4f (structurally zero)\n'], sstFrac);

figs.save_fig(h, 'F_anisotropy');
end

% =========================================================================
function lab = local_label(runRoot, name)
%LOCAL_LABEL  Panel caption built from the case's OWN dictionary.
%   The point is mechanical: the caption is derived from the same files the
%   solver read, so it cannot drift from the data it sits above. If the
%   dictionary cannot be parsed the function errors rather than guessing - an
%   unlabelled panel is recoverable, a confidently wrong one is not.
%
%   Returns a CELL of caption lines. Two short lines fit the tile; one long
%   line runs under the colorbar and gets clipped, which is how a caption
%   becomes unreadable even when it is correct.
f = fullfile(runRoot, name, 'constant', 'turbulenceProperties');
txt = fileread(f);
mdl = regexp(txt, 'RASModel\s+(\w+)\s*;', 'tokens', 'once');
assert(~isempty(mdl), 'figs:noModel', 'No RASModel in %s', f);
switch mdl{1}
    case 'EBRSM'
        lab = {'EB-RSM intact'};
    case 'confinementRSM'
        cb = regexp(txt, '\<CB\s+([0-9.eE+-]+)\s*;', 'tokens', 'once');
        wg = regexp(txt, 'wallGroups\s*\((.*?)\)\s*;', 'tokens', 'once');
        assert(~isempty(cb) && ~isempty(wg), 'figs:noCoeffs', ...
            'CB or wallGroups missing from %s', f);
        ng = numel(regexp(wg{1}, '\([^()]*\)', 'match'));
        assert(ng >= 1, 'figs:noGroups', 'No wall groups parsed from %s', f);
        lab = {sprintf('present: %d group%s', ng, repmat('s',1,ng>1)), ...
               sprintf('C_B = %.3f', str2double(cb{1}))};
    otherwise
        lab = {mdl{1}};
end
end

function r = local_read(runRoot, name, ~)
%LOCAL_READ  Convergence-gated, not iteration-gated. See figs.read_certified.
[r, info] = figs.read_certified(runRoot, name);
if ~info.ok
    warning('figs:notConverged', ...
        'fig_anisotropy: dropping "%s" - %s', name, info.reason);
end
end

function v = local_peak(r)
[~, ~, A] = local_modelgrid(r);
[Y, Z]    = local_modelgrid(r);
a = find(Y(:,1) <= 0);  b = find(Z(1,:) <= 0);
a = a(3:end);  b = b(3:end);
Aq = A(a,b);
v = max(abs(Aq(:)));
end

function [Y, Z, A] = local_modelgrid(r)
[yu,~,iy] = uniquetol(r.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(r.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
Y = zeros(ny,nz); Z = Y; A = Y;
Y(lin) = r.y;  Z(lin) = r.z;  A(lin) = r.R(:,2) - r.R(:,3);
end

function [Y, Z, R] = local_dnsgrid(D, n)
Y = reshape(D.y, n, n);  Z = reshape(D.z, n, n);
R = reshape(D.R, n, n, 6);
if abs(Y(1,1) - Y(2,1)) < 1e-12
    Y = Y.'; Z = Z.'; R = permute(R, [2 1 3]);
end
end

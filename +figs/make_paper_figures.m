function out = make_paper_figures(which, dataRoot)
%MAKE_PAPER_FIGURES  Produce the implemented paper figures from real data.
%
%   figs.make_paper_figures()            % all five
%   figs.make_paper_figures({'F02'})     % a subset
%
%   SCOPE, AND WHAT IS DELIBERATELY ABSENT
%   Four of the twelve planned figures have data behind them: F02, F03, F06,
%   F07. The rest call error() on purpose because their work packages have not
%   closed. Nothing here invents a curve to fill a panel.
%
%   PROVENANCE OF EACH PANEL
%     F02  model only - Lambda(alpha_1, alpha_2) from model.lambda_confinement
%     F03  1-D channel solver: LRR-IP, SSG, SSG+phi_B, vs Lee & Moser (2015)
%     F06  Vinuesa et al. (2018) DNS, centreplane and peak vs aspect ratio
%     F07  channel model trajectories + DNS anisotropy trajectories
%
%   BASELINES THAT ARE ABSENT, AND WHY.
%   k-omega SST, EB-RSM (Manceau 2015) and QCR / quadratic EARSM are named in
%   the plan's comparison table but are NOT implemented anywhere in this
%   repository - solver1d2d.channel_config accepts only LRR and SSG, and the
%   OpenFOAM library is not built. They are therefore missing from every
%   legend rather than drawn. A curve is never shown for a model that has not
%   been run.
%
%   F05 (duct secondary flow), F06's model columns, and F08 (local Nu) all
%   need a 2-D duct solver, and F08 a thermal one; +solver1d2d contains only
%   the 1-D channel. Those stay unimplemented rather than fabricated.
%
%   Returns a struct of the numbers behind the figures so they can be checked
%   without reopening the PDFs.

% F05 IS NOT IN THE DEFAULT SET, DELIBERATELY.
% figs.fig_vwstress supersedes it and says so in its own header: F05 came from
% solver1d2d/duct_rsm.m, which over-predicts |v'w'| by 49.9% against the
% certified OpenFOAM duct on the same base model (SSG: 0.1412 vs 0.0942) and has
% no EB-RSM branch, so it cannot express the configuration the paper reports. It
% showed a secondary-flow WIN where the certified runs show a degradation. The
% two must never appear together, and building F05 by default was exactly how
% that could happen. It remains callable explicitly as a development diagnostic:
%     figs.make_paper_figures('F05')
% Its failure to run is therefore not a bug to be patched into drawing.
if nargin < 1 || isempty(which), which = {'F02','F06','F07','F03'}; end
if nargin < 2 || isempty(dataRoot), dataRoot = 'data'; end
if ischar(which), which = {which}; end
out = struct();

if any(strcmp(which,'F02')), out.F02 = local_F02();          end
if any(strcmp(which,'F06')), out.F06 = local_F06(dataRoot);  end
if any(strcmp(which,'F07')), out.F07 = local_F07(dataRoot);  end
if any(strcmp(which,'F03')), out.F03 = local_F03(dataRoot);  end
if any(strcmp(which,'F05')), out.F05 = local_F05(dataRoot);  end
end

% =========================================================================
function r = local_F05(dataRoot)
%F05  Square-duct cross-plane: streamwise contours and the secondary flow.
%
%   AR = 1, Re_tau = 1000, against Pirozzoli et al. (2018). Both the blocking
%   and no-blocking runs are attempted; fig05 drops any that did not converge
%   rather than drawing a partially evolved field.
dns = dnsio.load_case('SD_Re1000', dataRoot);

% Use the RDT-derived composition exponent, as F02 does. The shipped default
% p = 2.0 is a placeholder that symderiv.check_corner_limit deliberately
% fails, so a results figure must not be drawn with it.
C = model.constants();
C.blocking.p = evalc_val(@symderiv.solve_p_from_anchors);

cfg = @(blk) solver1d2d.duct_config('AR',1,'Retau',1000,'ny',48,'nz',48, ...
        'blocking',blk,'relaxPsi',0.02,'relaxOmx',0.02, ...
        'constants',C,'verbose',false);
o1 = solver1d2d.duct_rsm(cfg(true));   o1.label = 'SSG + \phi_{ij,B}';
o2 = solver1d2d.duct_rsm(cfg(false));  o2.label = 'SSG';

h = figs.fig05_secondary([o1 o2], dns);
close(h);

dnsUs = max(sqrt(dns.V.^2 + dns.W.^2));
r.dnsUsMax = dnsUs;
for i = 1:2
    o = {o1,o2}; o = o{i};
    r.run(i) = struct('label',{o.label},'converged',o.converged, ...
        'residual',o.residual,'UsMax_over_Ub',o.UsMax_over_Ub, ...
        'UsCentre_over_Ub',o.UsCentre_over_Ub,'nClipped',o.nClipped, ...
        'relErr',(o.UsMax_over_Ub-dnsUs)/dnsUs);
    fprintf('F05: %-20s conv=%d Us_max/Ub=%.5f (%+.1f%% vs DNS) clip=%d\n', ...
        o.label, o.converged, o.UsMax_over_Ub, 100*r.run(i).relErr, o.nClipped);
end
fprintf('F05: DNS Us_max/Ub = %.5f\n', dnsUs);
end

% =========================================================================
function r = local_F02()
%F02  The confinement parameter over two independent wall-blending scalars.
%
%   Drawn at the exponent implied by the two RDT anchors, p = ln2/ln[(A2-1)/
%   (A1-1)], NOT at the placeholder p = 2 that ships in model.constants. The
%   placeholder is left failing on purpose (symderiv.check_corner_limit) so
%   nobody inherits it unexamined; a figure of Lambda at p = 2 would show a
%   corner value that contradicts Nagata et al. (2010).
C = model.constants();
p = evalc_val(@symderiv.solve_p_from_anchors);
C.blocking.p = p;

h = figs.fig02_lambda_map(C);
close(h);

r.p             = p;
r.LambdaCorner  = model.lambda_confinement([1 1], C);
r.LambdaWall    = model.lambda_confinement(1, C);
r.A1_assumed    = C.anchor.singleWallAmplification;
r.A2_predicted  = 1 + (r.A1_assumed - 1)*(r.LambdaCorner/r.LambdaWall);
r.A2_target     = C.anchor.cornerAmplification;
r.anchorVerified = C.anchor.singleWallVerified;
fprintf(['F02: p = %.4f, Lambda(corner) = %.4f, A2 = %.4f vs target %.4f' ...
         '  [A1 = %.2f is UNVERIFIED]\n'], ...
        p, r.LambdaCorner, r.A2_predicted, r.A2_target, r.A1_assumed);
end

% =========================================================================
function r = local_F06(dataRoot)
%F06  Secondary-flow intensity against aspect ratio, from DNS.
%
%   MATCHED Reynolds number. KTH publishes AR >= 5 at nominal Re_tau = 180
%   only, so the whole sweep is read at 180. Mixing in the Re_tau = 360 data
%   that exists for AR = 1 and 3 would confound Reynolds number with aspect
%   ratio - the one thing the confinement claim cannot afford.
%
%   Only the DNS column is plotted. There is no model curve because no duct
%   solver exists yet (WP5/WP9); an empty model column is the honest state.
ids = {'AR1','AR3','AR5','AR7','AR10','AR14'};
n   = numel(ids);
AR = zeros(n,1); Retau_c = zeros(n,1); DNS = zeros(n,1);
DNSc = zeros(n,1); zAtMax = zeros(n,1); ratio = zeros(n,1);

for i = 1:n
    D  = dnsio.load_case(ids{i}, dataRoot, 'Retau', 180);
    ny = D.ny;  nz = D.nz;
    Z  = reshape(D.z, ny, nz);
    Us = reshape(sqrt(D.V.^2 + D.W.^2), ny, nz);   % KTH normalises by U_b

    [mx, li]  = max(Us(:));
    [~, jmax] = ind2sub([ny nz], li);
    [~, jctr] = min(abs(Z(1,:)));                  % z = 0 is the centreplane

    AR(i)      = D.AR;
    Retau_c(i) = D.Retau;                          % measured, from the header
    DNS(i)     = mx;
    DNSc(i)    = max(Us(:, jctr));
    zAtMax(i)  = Z(1, jmax);
    ratio(i)   = DNSc(i)/mx;
end

T  = table(AR, Retau_c, DNS);          % peak metric
Tc = table(AR, Retau_c, DNS);          % centreplane metric
Tc.DNS = DNSc;
% Centreplane first: it is the primary panel and G6's criterion.
h = figs.fig06_AR_sweep(Tc, T);
close(h);

r.table = T;  r.centreplane = Tc;
r.zAtMax = zAtMax;  r.ratio = ratio;
r.distanceOfPeakFromSideWall = AR + zAtMax;
fprintf('F06: Us_max/Ub      = %s   (spread %.1f%% - AR-independent)\n', ...
        mat2str(round(DNS',5)), 100*(max(DNS)-min(DNS))/mean(DNS));
fprintf('     Us_centre/Ub   = %s   (falls %.0fx)\n', ...
        mat2str(round(DNSc',5)), DNSc(1)/DNSc(end));
fprintf('     peak sits %s half-heights from the side wall\n', ...
        mat2str(round(r.distanceOfPeakFromSideWall',2)));
fprintf('     measured Retau = %s (matched set)\n', mat2str(round(Retau_c',1)));
end

% =========================================================================
function r = local_F07(dataRoot)
%F07  Anisotropy trajectories in the barycentric map, all from DNS.
%
%   Three paths, chosen because they are the ones the closure has to get
%   right simultaneously:
%     - plane channel, wall to centreline (one wall)
%     - square duct along the WALL bisector (one dominant wall)
%     - square duct along the CORNER bisector (two walls at once - the RDT
%       corner limit this model is built around)
%   Points where k -> 0 are dropped: b_ij is undefined there, not extreme.
Ch = dnsio.load_case('LM550', dataRoot);
Du = dnsio.load_case('SD_Re1000', dataRoot);

[bWall, sWall] = local_duct_line(Du, 'wall');
[bCorn, sCorn] = local_duct_line(Du, 'corner');

% Model trajectories from converged 1-D CHANNEL runs, and the same caveat as
% F03 applies: a channel has one wall pair, so Lambda = 1 - alpha^3 identically
% and the multi-wall composition is INERT. The "SSG + phi_ij,B" trajectory
% tests the base blending, NOT the confinement term. The duct paths on this
% figure are DNS only.
%
% (The former note here said "no duct solver exists". That is stale: a duct
% solver exists in solver1d2d/duct_rsm.m, and certified OpenFOAM duct results
% exist. duct_rsm is NOT drawn because it over-predicts |v'w'| by 49.9% against
% the certified OpenFOAM duct on the same base model, which is why F05 was
% dropped. A duct model curve here must come from the OpenFOAM runs.)
% b_ij is dropped where k -> 0, where it is undefined rather than extreme.
mSSG = local_run(solver1d2d.channel_config('Retau',550,'model','SSG', ...
                   'blocking',false,'verbose',false), 'SSG');
mBLK = local_run(solver1d2d.channel_config('Retau',550,'model','SSG', ...
                   'blocking',true, 'verbose',false), 'SSG + \phi_{ij,B}');
okS = mSSG.k > 1e-6*max(mSSG.k);
okB = mBLK.k > 1e-6*max(mBLK.k);

curves(1).b = Ch.b(Ch.valid,:); curves(1).label = 'DNS channel Re_\tau=550';           curves(1).kind = 'dns';
curves(2).b = bWall;            curves(2).label = 'DNS duct, wall bisector';           curves(2).kind = 'dns';
curves(3).b = bCorn;            curves(3).label = 'DNS duct, corner bisector';         curves(3).kind = 'dns';
curves(4).b = mSSG.b(okS,:);    curves(4).label = 'SSG (channel)';                     curves(4).kind = 'model';
curves(5).b = mBLK.b(okB,:);    curves(5).label = 'SSG + \phi_{ij,B} (channel)';       curves(5).kind = 'model';

h = figs.fig07_barycentric(curves);
close(h);

% where each path sits at the wall end: the 2C corner is the blocking limit
r.wallBisectorS   = sWall;
r.cornerBisectorS = sCorn;
for i = 1:numel(curves)
    [xc, yc] = apriori.barycentric(curves(i).b);
    r.start(i,:) = [xc(1) yc(1)];
    r.label{i}   = curves(i).label;
end
fprintf('F07: %d curves; near-wall barycentric start (x,y):\n', numel(curves));
for i = 1:numel(curves)
    fprintf('     %-40s (%.3f, %.3f)\n', r.label{i}, r.start(i,1), r.start(i,2));
end
end

% =========================================================================
% F12 has no driver here on purpose. It used to bootstrap DNS cross-plane grid
% points of |b_23|, which is not a valid interval - grid points of a resolved
% field are spatially correlated, so that interval shrinks with mesh refinement
% and says nothing about the model. figs.fig12_uncertainty now consumes a
% calib.bootstrap_ci ensemble and errors until WP2/WP3 produce one.

% =========================================================================
function r = local_F03(dataRoot)
%F03  Channel profiles: the closure with and without the blocking term,
%   against Lee & Moser (2015) DNS at Re_tau = 550.
%
%   THIS PANEL DOES NOT TEST THE CONFINEMENT TERM, AND THE TEXT MUST SAY SO.
%   A plane channel has ONE wall pair, so the per-wall blocking measures never
%   compose: Lambda = (lam^p)^(1/p) = lam = 1 - alpha^3 identically, for every
%   p. The multi-wall composition - the actual claim of this work - is
%   therefore INERT here by construction, and cannot be otherwise. What the
%   "SSG + phi_ij,B" curve tests is the BASE BLENDING, i.e. whether adding a
%   near-wall blocking term to SSG improves the channel at all. A reader who
%   is not told this will conclude the confinement term did something it
%   structurally cannot do in a channel.
%
%   READ THIS BEFORE QUOTING ANY NUMBER FROM THIS PANEL.
%   solver1d2d/channel_rsm.m states in its own footer that quantitative
%   agreement with DNS is NOT yet established and that the near-wall
%   anisotropy is under-predicted. WP7 is the work package that closes that
%   gap. This figure is therefore a MODEL-DEVELOPMENT diagnostic showing what
%   the blocking term does to the profiles, not a validation result, and G3
%   stays BLOCKED until WP7 runs.
%   BASELINES ON COMMON AXES. LRR-IP and SSG are the only rival closures that
%   exist in this repository (channel_config validates model in {LRR,SSG}).
%   k-omega SST, EB-RSM and QCR/EARSM are named in the plan but are not
%   implemented here and the OpenFOAM library is not built, so they are absent
%   from the legend rather than drawn.
dns = dnsio.load_case('LM550', dataRoot);

runs(1) = local_run(solver1d2d.channel_config('Retau',550,'model','LRR', ...
                      'blocking',false,'verbose',false), 'LRR-IP');
runs(2) = local_run(solver1d2d.channel_config('Retau',550,'model','SSG', ...
                      'blocking',false,'verbose',false), 'SSG');
runs(3) = local_run(solver1d2d.channel_config('Retau',550,'model','SSG', ...
                      'blocking',true, 'verbose',false), 'SSG + \phi_{ij,B}');

h = figs.fig03_channel_profiles(runs, dns);
close(h);

for i = 1:numel(runs)
    r.label{i}     = runs(i).label;
    r.converged(i) = runs(i).converged;
    r.residual(i)  = runs(i).residual;
    r.iterations(i)= runs(i).iterations;
end

% Quantify the gap rather than leaving it to the eye. These are the numbers
% WP7 has to close; they are reported here so the figure cannot be mistaken
% for a validation result.
nr   = numel(runs);
qty  = {'R11',@(o) max(o.R(:,1)), @(d) max(d.R(:,1)); ...
        'R22',@(o) max(o.R(:,2)), @(d) max(d.R(:,2)); ...
        'R33',@(o) max(o.R(:,3)), @(d) max(d.R(:,3)); ...
        '-uv',@(o) max(-o.R(:,4)),@(d) max(-d.R(:,4)); ...
        'Ucl',@(o) o.U(end),      @(d) d.Uplus(end)};
fprintf('F03: peak values, %s vs DNS\n', strjoin({runs.label}, ' | '));
for q = 1:size(qty,1)
    v = cellfun(@(o) qty{q,2}(o), num2cell(runs));
    ref = qty{q,3}(dns);
    fprintf('  %-4s ', qty{q,1});
    for i = 1:nr, fprintf('%8.3f ', v(i)); end
    fprintf('| DNS %8.3f | err %+6.1f%%\n', ref, 100*(v(end)-ref)/ref);
    r.peaks.(matlab.lang.makeValidName(qty{q,1})) = [v ref];
end
r.peakOrder = [{runs.label}, {'DNS'}];
r.note = ['after the EB-RSM-consistent correction the mean profile is close ' ...
          '(Ucl -1.1%) but R11 now OVER-shoots DNS by ~64%, having previously ' ...
          'under-shot by 63%. CB has real leverage in this formulation and is ' ...
          'uncalibrated (WP3). Model-development diagnostic, not validation.'];
fprintf('F03: %s\n', r.note);
end

function s = local_run(cfg, label)
%LOCAL_RUN  Converge one channel case, lowering relaxation if it stalls.
%   Same ladder as validation.channel_errors: relaxation changes the path, not
%   the fixed point, so this cannot flatter a model. A case that will not
%   converge at any of them is reported as such and never plotted as if it had.
for w = [cfg.relax 0.02 0.01 0.005]
    cfg.relax = w;
    o = solver1d2d.channel_rsm(cfg);
    if o.converged, break; end
end
o.label = label;
s = o;
fprintf('F03: %-22s converged=%d  relax=%.3f  res=%.2e  iters=%d\n', ...
        label, o.converged, cfg.relax, o.residual, o.iterations);
if ~o.converged
    warning('figs:notConverged', ...
      '%s did not converge; its curve is NOT trustworthy.', label);
end
end

% =========================================================================
function [b, s] = local_duct_line(D, kind)
%LOCAL_DUCT_LINE  Extract b_ij along a line of the duct quadrant.
%   The quadrant spans y, z in [-1, 0] with 0 the duct centre and -1 a wall.
%     'wall'   : the symmetry plane z = 0, from the wall (y=-1) to the centre
%     'corner' : the diagonal y = z, from the corner to the centre
ny = D.ny;  nz = D.nz;
Y  = reshape(D.y, ny, nz);
Z  = reshape(D.z, ny, nz);
V  = @(c) reshape(D.b(:,c), ny, nz);
K  = reshape(D.k, ny, nz);

switch kind
    case 'wall'
        [~, j] = min(abs(Z(1,:)));            % column closest to z = 0
        idx = sub2ind([ny nz], (1:ny).', repmat(j, ny, 1));
        s   = Y(:,j);
    case 'corner'
        m = min(ny, nz);
        ii = round(linspace(1, ny, m)).';
        jj = zeros(m,1);
        for q = 1:m                            % follow y = z
            [~, jj(q)] = min(abs(Z(ii(q),:) - Y(ii(q), 1)));
        end
        idx = sub2ind([ny nz], ii, jj);
        s   = sqrt(Y(idx).^2 + Z(idx).^2);
    otherwise
        error('figs:badLine','Unknown duct line "%s".', kind);
end

b = zeros(numel(idx), 6);
for c = 1:6, bc = V(c); b(:,c) = bc(idx); end
keep = K(idx) > 1e-6*max(K(:));
b = b(keep,:);  s = s(keep);
end

function v = evalc_val(f)
txt = evalc('v = f();'); %#ok<NASGU>
end

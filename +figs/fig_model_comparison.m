function [h, T] = fig_model_comparison(runRoot, opts)
%FIG_MODEL_COMPARISON  Every closure, one mesh, one convergence criterion.
%
%   [h, T] = figs.fig_model_comparison()
%
%   WHAT MAKES THIS COMPARABLE, AND WHY THAT IS THE POINT.
%   Published model comparisons are usually assembled from numbers computed by
%   different groups, on different meshes, at different Reynolds numbers, with
%   convergence criteria that are rarely stated. Every model drawn here was run
%   by us on the SAME 120x120 mesh, at the SAME Re_tau = 1000, driven by the
%   same fixed pressure gradient, and every one of them passes the SAME exact
%   force-balance gate, mean|tau_w| = |dp/dx| A/P = 1.000 to within 2%. The
%   differences below are therefore differences between the closures, not
%   between the studies.
%
%   THE CLOSURES ARE THE RELATED WORK.
%     k-omega SST   Menter (1994) AIAA J. 32:1598-1605
%     LRR-IP        Launder, Reece & Rodi (1975) J. Fluid Mech. 68:537-566
%     SSG           Speziale, Sarkar & Gatski (1991) J. Fluid Mech. 227:245-272
%     EB-RSM        Manceau (2015) Int. J. Heat Fluid Flow 51:195-220
%     present       this work, C_B = 5, one and two wall groups
%   Reference DNS: Pirozzoli et al. (2018) J. Fluid Mech. 840:631-655.
%
%   NO LITERATURE NUMBERS ARE PLOTTED. Values quoted from other papers were
%   obtained on other meshes at other Reynolds numbers with other convergence
%   standards, and mixing them into these bars would destroy exactly the
%   like-for-like property that this figure exists to provide. Where a
%   published value is relevant it belongs in the text with its citation.
%
%   HONEST FRAMING OF THE RESULT. The present closure at C_B = 5 with one wall
%   group IS EB-RSM - that is the verified reduction, not a competing entry -
%   and the two-group variant is the contribution. The bars show that the
%   contribution changes U_b and the normal-stress anisotropy by ~0.2% and
%   degrades v'w'. This figure is not built to make the closure win.

if nargin < 1 || isempty(runRoot)
    runRoot = '//wsl.localhost/Ubuntu/home/asus/run/duct';
end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'tauTol'), opts.tauTol = 0.02; end
gate = struct('tauTol', opts.tauTol, 'driftTol', 0.01);

s = figs.style();

% Re-matched DNS reference. The SD_Re1000 dataset is really Re_tau = 1052
% (Pirozzoli et al. 2018); our runs are at exactly 1000, so the bulk reference
% carries a log-law shift of -0.12.
D    = dnsio.load_case('SD_Re1000');
UbD  = 19.0757;
ref.Ub = UbD + log(1000/1052)/0.41;
n    = round(sqrt(numel(D.y)));
[~, ~, RD] = local_dnsgrid(D, n);
ii   = 3:n-2;
aD   = RD(:,:,2) - RD(:,:,3);
vwD  = RD(:,:,6);
ref.aniso = max(abs(reshape(aD(ii,ii),[],1)));
ref.vw    = max(abs(reshape(vwD(ii,ii),[],1)));

cases = {
 'kOmegaSST', 'k-\omega SST',        'EVM'
 'LRR',       'LRR-IP',              'RSM'
 'SSG',       'SSG',                 'RSM'
 'EBRSM',     'EB-RSM',              'RSM'
 'reduce',    'present, 1 group',    'this'
 'cb_5p0',    'present, 2 groups',   'this'
};

lbl = {}; kind = {}; Ub = []; an = []; vw = []; dropped = {};
for i = 1:size(cases,1)
    [x, info] = figs.read_certified(runRoot, cases{i,1}, gate);
    if isempty(x)
        dropped{end+1} = sprintf('%s (%s)', cases{i,1}, info.reason); %#ok<AGROW>
        continue
    end
    m = local_metrics(x);
    lbl{end+1}  = cases{i,2};  kind{end+1} = cases{i,3}; %#ok<AGROW>
    Ub(end+1,1) = m.Ub;  an(end+1,1) = m.aniso;  vw(end+1,1) = m.vw; %#ok<AGROW>
end
assert(numel(lbl) >= 4, 'figs:tooFewModels', ...
    ['Need at least four certified models for a comparison; got %d. ' ...
     'Dropped: %s'], numel(lbl), strjoin(dropped, '; '));
if ~isempty(dropped)
    warning('figs:someDropped', 'fig_model_comparison dropped: %s', ...
            strjoin(dropped, '; '));
end

eUb = 100*(Ub - ref.Ub)/ref.Ub;
eAn = 100*(an - ref.aniso)/ref.aniso;
eVw = 100*(vw - ref.vw)/ref.vw;
T = table(lbl(:), Ub, eUb, an, eAn, vw, eVw, ...
    'VariableNames', {'model','Ub','errUb','aniso','errAniso','vw','errVw'});

% Colour by family, so "which of these is a second-moment closure" is visible
% without reading the legend.
col = zeros(numel(lbl),3);
for i = 1:numel(lbl)
    switch kind{i}
        case 'EVM',  col(i,:) = s.colors(2,:);
        case 'RSM',  col(i,:) = s.colors(4,:);
        otherwise,   col(i,:) = s.colors(3,:);
    end
end

h = figure('Position',[60 60 1150 380]);
tiledlayout(1,3,'Padding','compact','TileSpacing','compact');
panels = {eUb, 'U_b error (%)', 'bulk velocity'; ...
          eAn, '|R_{22}-R_{33}| error (%)', 'normal-stress anisotropy'; ...
          eVw, '|v''w''| error (%)', 'secondary shear stress'};
for p = 1:3
    ax = nexttile; hold on
    b = bar(1:numel(lbl), panels{p,1}, 0.62, 'FaceColor','flat', 'EdgeColor','none');
    b.CData = col;
    yline(0, 'k-', 'LineWidth', 1.0);
    % A structurally zero prediction is not a small error - it is the absence
    % of the mechanism. Mark it rather than letting a -100% bar read as "bad".
    for i = 1:numel(lbl)
        if strcmp(kind{i},'EVM') && p > 1
            text(i, panels{p,1}(i)/2, 'identically zero', 'Rotation',90, ...
                 'HorizontalAlignment','center', 'FontSize', s.fontSize-3, ...
                 'Color','w', 'FontWeight','bold');
        end
    end
    xticks(1:numel(lbl)); xticklabels(lbl); xtickangle(38);
    ylabel(panels{p,2});
    title(panels{p,3}, 'FontWeight','normal', 'FontSize', s.fontSize-1);
    grid on; box on; set(gca,'FontSize',s.fontSize-1,'Layer','top');
    ylim(local_pad(panels{p,1}));
end
% LRR and SSG are shown OUTSIDE their design configuration and are not fair
% baselines. Both are high-Re closures with no low-Re damping, run here on a
% wall-resolved y+ = 0.57 mesh because that is what the other models require;
% much of their error is that mismatch rather than the closure. They are kept
% because two classical RSMs failing badly on this flow is informative, but the
% reason is stated on the figure itself so the bars cannot be read as a fair
% contest. The baseline that IS fairly configured, and the one this work must
% beat, is EB-RSM.
%
% Re-running them with wall functions on a coarser mesh was considered and
% rejected: it would break the like-for-like property this figure exists for
% (same mesh, same Re, same convergence gate) and would change no conclusion,
% since the ablation is 1-group vs 2-group and involves neither model.
% THE SUBTITLE IS SPLIT ACROSS THREE SHORT LINES. As one long line it ran past
% both figure edges and was clipped to "...and SSG are high-Re models shown
% outside their design configuration - not fair baselines (see", which loses the
% qualification it exists to make. sgtitle does not wrap, so the wrapping is
% done here.
sgtitle({sprintf(['Square duct, Re_\\tau = 1000, 120\\times120, all models ' ...
                  'certified to mean|\\tau_w| = 1 within %.0f%%'], 100*opts.tauTol), ...
         'LRR and SSG are high-Re models shown outside their', ...
         'design configuration - not fair baselines (see caption)'}, ...
        'FontSize', s.fontSize-1, 'FontWeight','normal');

figs.save_fig(h, 'F_model_comparison');
end

% =========================================================================
function yl = local_pad(v)
lo = min([v(:); 0]); hi = max([v(:); 0]);
pad = 0.12*max(hi-lo, eps);
yl = [lo-pad, hi+pad];
end

function m = local_metrics(s)
[yu,~,iy] = uniquetol(s.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(s.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
U = zeros(ny,nz); U(lin) = s.U(:,1);
R = zeros(ny,nz,6);
for q = 1:6, Tm = zeros(ny,nz); Tm(lin) = s.R(:,q); R(:,:,q) = Tm; end
dy = local_dv(yu); dz = local_dv(zu);
W  = dy*dz.';
m.Ub = sum(sum(W.*U))/sum(W(:));
a = find(yu<=0); b = find(zu<=0);
a = a(3:end); b = b(3:end);
A = R(:,:,2)-R(:,:,3); V = R(:,:,6);
Aq = A(a,b); Vq = V(a,b);
m.aniso = max(abs(Aq(:)));
m.vw    = max(abs(Vq(:)));
end
function d = local_dv(v)
v = v(:); e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)]; d = diff(e);
end
function [Y, Z, R] = local_dnsgrid(D, n)
Y = reshape(D.y, n, n); Z = reshape(D.z, n, n); R = reshape(D.R, n, n, 6);
if abs(Y(1,1) - Y(2,1)) < 1e-12
    Y = Y.'; Z = Z.'; R = permute(R, [2 1 3]);
end
end

function S = ar_sweep(dataRoot, opts)
%AR_SWEEP  Model vs DNS secondary flow across aspect ratio (WP9 / gate G6).
%
%   S = validation.ar_sweep()
%
%   Runs solver1d2d.duct_rsm at AR = 1, 3, 5, 7, 10, 14.4 and compares against
%   the Vinuesa, Schlatter & Nagib (2018) DNS.
%
%   MATCHED REYNOLDS NUMBER. Everything is run at nominal Re_tau = 180,
%   because that is the only value KTH publishes for AR >= 5. Running the
%   narrow ducts at 360 and the wide ones at 180 would confound Reynolds
%   number with aspect ratio, which is exactly the confusion the confinement
%   claim cannot afford.
%
%   NO CASE IS CALIBRATED. The constants are whatever model.constants ships;
%   nothing here is fitted to any aspect ratio. So this measures a genuinely
%   held-out prediction across the sweep - but it is NOT the "calibrate at
%   AR=1, predict AR>1" protocol G6.calibrated_on asks for, because no
%   calibration has been run at all. That field is deliberately not returned.
%
%   Results are cached to results/ar_sweep.mat because the sweep is hours of
%   compute; pass opts.force = true to recompute.

if nargin < 1 || isempty(dataRoot), dataRoot = 'data'; end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'ny'),      opts.ny = 40;        end
if ~isfield(opts,'nzCap'),   opts.nzCap = 4;      end   % nz <= nzCap*ny
if ~isfield(opts,'Retau'),   opts.Retau = 180;    end
if ~isfield(opts,'maxIter'), opts.maxIter = 5000; end
if ~isfield(opts,'relax'),   opts.relax = 0.02;   end
if ~isfield(opts,'blocking'),opts.blocking = true;end
if ~isfield(opts,'force'),   opts.force = false;  end

cacheFile = fullfile('results','ar_sweep.mat');
if ~opts.force && exist(cacheFile,'file') == 2
    L = load(cacheFile);  S = L.S;
    fprintf('ar_sweep: loaded cache %s (pass opts.force to recompute)\n', cacheFile);
    return
end

ids = {'AR1','AR3','AR5','AR7','AR10','AR14'};
n   = numel(ids);
AR = zeros(n,1); Retau_c = zeros(n,1);
dnsPk = zeros(n,1); dnsCt = zeros(n,1);
modPk = nan(n,1);   modCt = nan(n,1);  conv = false(n,1);  resid = nan(n,1);

for i = 1:n
    D  = dnsio.load_case(ids{i}, dataRoot, 'Retau', opts.Retau);
    ny = D.ny;  nz = D.nz;
    Z  = reshape(D.z, ny, nz);
    Us = reshape(sqrt(D.V.^2 + D.W.^2), ny, nz);   % KTH normalises by U_b
    [~, jctr] = min(abs(Z(1,:)));                  % z = 0 is the centreplane

    AR(i)      = D.AR;
    Retau_c(i) = D.Retau;
    dnsPk(i)   = max(Us(:));
    dnsCt(i)   = max(Us(:, jctr));

    nzM = max(16, round(opts.ny * min(AR(i), opts.nzCap)));
    o = solver1d2d.duct_rsm(solver1d2d.duct_config( ...
          'AR',AR(i), 'Retau',opts.Retau, 'ny',opts.ny, 'nz',nzM, ...
          'blocking',opts.blocking, 'maxIter',opts.maxIter, ...
          'relaxPsi',opts.relax, 'relaxOmx',opts.relax, 'verbose',false));
    conv(i)  = o.converged;
    resid(i) = o.residual;
    if o.converged                       % a drifting field is not a prediction
        modPk(i) = o.UsMax_over_Ub;
        modCt(i) = o.UsCentre_over_Ub;
    end
    fprintf(['ar_sweep AR=%4.1f (grid %dx%d): conv=%d res=%.2e | ' ...
             'peak mod %.5f dns %.5f | centre mod %.5f dns %.5f\n'], ...
        AR(i), opts.ny, nzM, conv(i), resid(i), modPk(i), dnsPk(i), ...
        modCt(i), dnsCt(i));
end

S.AR = AR;  S.Retau_c = Retau_c;
S.dnsPeak = dnsPk;  S.dnsCentre = dnsCt;
S.modPeak = modPk;  S.modCentre = modCt;
S.converged = conv;  S.residual = resid;
S.opts = opts;

% Held-out centreplane error, over the cases that actually converged.
ok = conv & isfinite(modCt);
if any(ok)
    S.centreRelErr = abs(modCt(ok) - dnsCt(ok))./dnsCt(ok);
    S.Us_centreplane_rel_error_all_AR = max(S.centreRelErr);
    S.arUsed = AR(ok);
end

if ~exist('results','dir'), mkdir('results'); end
save(cacheFile, 'S');
fprintf('ar_sweep: %d/%d converged; cached to %s\n', sum(conv), n, cacheFile);
end

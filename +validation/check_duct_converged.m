function [ok, R] = check_duct_converged(caseDir, opts)
%CHECK_DUCT_CONVERGED  Is a square-duct run actually converged?
%
%   [ok, R] = validation.check_duct_converged(caseDir)
%
%   WHY THIS EXISTS. An earlier set of results was reported from runs that had
%   merely reached endTime, not convergence. Every quantity was still drifting
%   ~2.7% per 2000 iterations, and a bulk velocity happened to pass through the
%   DNS value on the way past. Iteration count is a compute budget, not a
%   convergence criterion, and nothing may be quoted from a run that only
%   satisfies the former.
%
%   THREE INDEPENDENT TESTS, all reported:
%
%   1. SOLUTION DRIFT. |dU_b| between the last two written checkpoints,
%      relative. This is the direct statement that the answer has stopped
%      moving.
%
%   2. GLOBAL FORCE BALANCE - the strongest test, because it is exact and
%      mesh-independent. With a fixed streamwise gradient the steady state
%      requires
%           mean|tau_w| = |dp/dx| * A / P = 2*(2h)^2/(8h) = 1
%      for u_tau = 1. Any departure is unconverged momentum, and unlike a
%      residual it has a physical scale.
%
%   3. LINEAR RESIDUALS, reported for completeness. They are the weakest of the
%      three: small residuals are necessary but not sufficient, as this case
%      demonstrated.
%
%   ok is true only if ALL of drift, force balance and residual pass.

if nargin < 2, opts = struct(); end
if ~isfield(opts,'driftTol'), opts.driftTol = 0.002;  end   % 0.2% per checkpoint
if ~isfield(opts,'tauTol'),   opts.tauTol   = 0.01;   end   % 1% on the balance
if ~isfield(opts,'resTol'),   opts.resTol   = 1e-6;   end
if ~isfield(opts,'tauTarget'),opts.tauTarget= 1.0;    end
if ~isfield(opts,'walls'), opts.walls = {'bottomWall','topWall','leftWall','rightWall'}; end

R = struct();

% ---- 1. drift between the last two checkpoints ------------------------
d  = dir(caseDir);
tn = {d([d.isdir]).name};
tv = str2double(tn);
sel = ~isnan(tv) & tv > 0;
[tv, o] = sort(tv(sel));  tn = tn(sel);  tn = tn(o);
assert(numel(tn) >= 2, 'validation:tooFewCheckpoints', ...
    '%s has %d written time(s); at least two are needed to measure drift.', ...
    caseDir, numel(tn));

Ub = nan(1,2);
for j = 1:2
    s = foam.read_case(caseDir, tn{end-2+j});
    Ub(j) = local_Ub(s);
end
R.times   = tv(end-1:end);
R.Ub      = Ub;
R.drift   = abs(Ub(2)-Ub(1))/max(abs(Ub(2)), eps);
R.driftOK = R.drift <= opts.driftTol;

% ---- 2. global force balance ------------------------------------------
% Area-weighted mean over all wall faces. Face areas are equal along a wall
% only if the mesh is uniform in that direction, which it is not, so the
% patch values are weighted by face area recovered from the cell centres.
% tau_w IS COMPUTED FROM THE INTERNAL FIELD, not from the wallShearStress
% function object. Two reasons, both learned the hard way:
%   - that function object writes onEnd, so it exists only after a solver has
%     exited normally. Judging a RUNNING case then becomes impossible, and
%     forcing a clean exit turned out to be unreliable (a running solver did
%     not pick up a lowered endTime even with runTimeModifiable true).
%   - AREA WEIGHTING is essential and easy to get wrong. The mesh is graded
%     60:1, so wall-face areas vary by that factor along one wall; an
%     unweighted face mean is a different quantity entirely. That error
%     reported k-omega SST as 33% out of balance while its drift was 0.013% -
%     a steady solution apparently violating an exact momentum balance, which
%     is impossible, and is what exposed the bug.
%
% With y+ < 1 at the first cell (0.57 on the 120^2 mesh) the sublayer is
% resolved and U+ = y+, so tau_w = nu*U_1/y_1. Cross-checked against the
% function object on four cases: agreement to ratio 1.000.
sFull = foam.read_case(caseDir, tn{end});
nu    = local_nu(caseDir);
[yu,~,iy] = uniquetol(sFull.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(sFull.z, 1e-7, 'DataScale', 1);
ny = numel(yu);  nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
U = zeros(ny,nz);  U(lin) = sFull.U(:,1);
dzv = local_dv(zu);   dyv = local_dv(yu);
h   = 1;                                  % half-width; walls at -h and +h
% All four walls, area-weighted. Rows 1/end are the y-walls, columns the z.
tauB = nu*U(1,:).'   /(yu(1)   + h);
tauT = nu*U(end,:).' /(h - yu(end));
tauL = nu*U(:,1)     /(zu(1)   + h);
tauR = nu*U(:,end)   /(h - zu(end));
tw = [tauB; tauT; tauL; tauR];
wt = [dzv(:); dzv(:); dyv(:); dyv(:)];
R.tau    = sum(wt.*abs(tw))/sum(wt);
R.tauErr = abs(R.tau - opts.tauTarget)/opts.tauTarget;
R.tauOK  = R.tauErr <= opts.tauTol;
R.nu     = nu;

% ---- 3. linear residuals ----------------------------------------------
R.res   = local_lastres(caseDir);
R.resOK = isfinite(R.res) && R.res <= opts.resTol;

ok = R.driftOK && R.tauOK && R.resOK;
R.ok = ok;
R.verdict = sprintf(['drift %.3f%% (%s) | mean|tau_w| %.4f, %.2f%% off balance ' ...
    '(%s) | residual %.2e (%s)'], 100*R.drift, local_pf(R.driftOK), ...
    R.tau, 100*R.tauErr, local_pf(R.tauOK), R.res, local_pf(R.resOK));
end

% ----------------------------------------------------------------------
function s = local_pf(b), if b, s = 'ok'; else, s = 'FAIL'; end, end

function d = local_dv(v)
%LOCAL_DV  Cell widths from cell-centre coordinates.
v = v(:);  e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)];  d = diff(e);
end

function nu = local_nu(caseDir)
%LOCAL_NU  Read the case's own viscosity; never assume Re_tau = 1000.
f = fullfile(caseDir, 'constant', 'transportProperties');
assert(isfile(f), 'validation:noTransport', 'Missing %s', f);
t = regexp(fileread(f), '\n\s*nu\s+([0-9.eE+-]+)\s*;', 'tokens', 'once');
assert(~isempty(t), 'validation:noNu', 'No nu entry in %s', f);
nu = str2double(t{1});
end

function Ub = local_Ub(s)
[yu,~,iy] = uniquetol(s.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(s.z, 1e-7, 'DataScale', 1);
dy = diff([yu(1); 0.5*(yu(1:end-1)+yu(2:end)); yu(end)]);
dz = diff([zu(1); 0.5*(zu(1:end-1)+zu(2:end)); zu(end)]);
w  = dy(iy).*dz(iz);
Ub = sum(w.*s.U(:,1))/sum(w);
end

function r = local_lastres(caseDir)
r = NaN;
L = fullfile(caseDir, 'log.simpleFoam');
if ~isfile(L), return; end
txt = fileread(L);
r = 0;
for f = {'Ux','Uy','Uz','p'}
    t = regexp(txt, ['Solving for ' f{1} ',\s*Initial residual = ([0-9.eE+-]+)'], 'tokens');
    if ~isempty(t), r = max(r, str2double(t{end}{1})); end
end
if r == 0, r = NaN; end
end

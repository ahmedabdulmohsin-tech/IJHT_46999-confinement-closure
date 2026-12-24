function [s, info] = read_certified(runRoot, name, opts)
%READ_CERTIFIED  Read a duct case ONLY if it is converged.
%
%   [s, info] = figs.read_certified(runRoot, name)
%
%   Returns s = [] and a reason when the case fails the convergence test, so a
%   caller can drop it from a figure and say which one it dropped.
%
%   WHY A SHARED GATE. The figure functions previously admitted any case whose
%   latest checkpoint matched a fixed iteration count. That is a compute budget,
%   not convergence: at 8000 iterations these runs were 13-37% out of the exact
%   momentum balance, and one of them crossed the DNS bulk velocity mid-swing,
%   which is how a spurious "+0.14%" reached a figure. Iteration count says
%   nothing; the force balance does.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'tauTol'),   opts.tauTol   = 0.02; end
if ~isfield(opts,'driftTol'), opts.driftTol = 0.01; end

info = struct('name', name, 'ok', false, 'reason', '', 'tau', NaN, 'time', '');
s = [];

cd_ = [runRoot '/' name];
try
    x = foam.read_case(cd_);
catch ME
    info.reason = sprintf('unreadable (%s)', ME.identifier);
    return
end
info.time = x.time;

try
    [~, R] = validation.check_duct_converged(cd_, opts);
catch ME
    info.reason = sprintf('convergence check failed (%s)', ME.identifier);
    return
end
info.tau = R.tau;

if ~R.tauOK
    info.reason = sprintf('force balance %.1f%% off (mean|tau_w| = %.4f) at t = %s', ...
                          100*R.tauErr, R.tau, x.time);
    return
end
if ~R.driftOK
    info.reason = sprintf('still drifting %.2f%% between checkpoints', 100*R.drift);
    return
end

info.ok = true;
s = x;
end

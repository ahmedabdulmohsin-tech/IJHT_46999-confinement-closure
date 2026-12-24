function S = nu_series(caseDir, nLast)
%NU_SERIES  Nu over the late checkpoints, classified STEADY / CYCLE / TRANSIENT.
%
%   S = validation.nu_series(caseDir)
%
%   WHY THIS EXISTS AS ONE FUNCTION. A case that has not settled and a case
%   that oscillates forever both show a spread in Nu across checkpoints, and
%   the difference between them decides whether a number may be reported at
%   all. Getting that test right in one place and calling it from both the data
%   matrix and the figures is the only way the two cannot disagree.
%
%   THE CLASSIFICATION
%     STEADY     spread below 0.5% of the mean. Report Nu at the last
%                checkpoint; there is no amplitude to quote.
%     CYCLE      spread at or above 0.5%, AND the series crosses its own mean
%                at least twice in the window. A self-sustained oscillation
%                returns; Nu is averaged over whole periods and the
%                half-amplitude is its uncertainty.
%     TRANSIENT  spread at or above 0.5% with fewer than two crossings, i.e.
%                the series is still drifting one way. NO Nu IS RETURNED.
%
%   The crossing test is what separates the last two. Without it a case a few
%   thousand iterations into its run looks exactly like a limit cycle: it has a
%   large spread and can sit inside the thermal gate while doing so, because
%   the gate compares the wall gradient with the global balance and both are
%   wrong together during a transient. th_gg_D at 4000 iterations passed the
%   gate at +1.68% and would have been reported as a cycle-averaged Nu of
%   55.738 +/- 8.99%. It was neither converged nor cycling.
%
%   A MINIMUM WINDOW IS ALSO REQUIRED. Two crossings can appear by chance in a
%   short series, so at least 8 checkpoints must be present before CYCLE can be
%   returned; below that the verdict is TRANSIENT.

if nargin < 2 || isempty(nLast), nLast = 16; end

S = struct('Nu',NaN,'amp',NaN,'gate',NaN,'certified',false,'iters',0, ...
           'Tb',NaN,'class','absent','t',[],'v',[],'note','absent', ...
           'period',NaN,'spread',NaN,'crossings',0);
if ~isfolder(caseDir), return; end

e = dir(caseDir); e = {e([e.isdir]).name};
n = str2double(e); n = reshape(sort(n(~isnan(n) & n > 0)), 1, []);
if isempty(n), S.note = 'no checkpoints'; S.class = 'none'; return; end
S.iters = n(end);

nn = n(max(1,end-nLast+1):end);
v = nan(1,numel(nn)); ib = nan(1,numel(nn)); tb = nan(1,numel(nn));
for q = 1:numel(nn)
    try
        [~, N] = evalc(sprintf('validation.nusselt(''%s'',''%d'')', caseDir, nn(q)));
        v(q) = N.NuBalance; ib(q) = N.imbalance; tb(q) = N.Tb/(N.nu*N.gradBalance);
    catch
    end
end
m = isfinite(v); nn = nn(m); v = v(m); ib = ib(m); tb = tb(m);
if isempty(v), S.note = 'unreadable'; S.class = 'none'; return; end
S.t = nn; S.v = v;

S.gate = ib(end);
S.certified = abs(S.gate) <= 2;
if ~S.certified
    S.class = 'gate';
    S.note = sprintf('thermal gate %+.2f%% at t = %d (tolerance 2%%)', S.gate, S.iters);
    return
end

S.spread = 100*(max(v)-min(v))/mean(v);
u = v - mean(v);
k = find(u(1:end-1) < 0 & u(2:end) >= 0);       % upward mean crossings
S.crossings = numel(k);

if S.spread < 0.5
    S.class = 'steady'; S.Nu = v(end); S.Tb = tb(end); S.note = '';
elseif S.crossings >= 2 && numel(v) >= 8
    S.class = 'cycle';
    if numel(k) >= 2, S.period = mean(diff(nn(k))); end
    p = 8*floor(numel(v)/8); if p < 8, p = numel(v); end
    w = v(end-p+1:end);
    S.Nu = mean(w); S.amp = 100*(max(w)-min(w))/2/mean(w);
    S.Tb = tb(end);
    S.note = sprintf('limit cycle, period ~%.0f iterations, %.2f%% half-amplitude', ...
                     S.period, S.amp);
else
    S.class = 'transient';
    S.certified = false;
    S.note = sprintf(['still transient at t = %d: Nu spread %.2f%% over the last ' ...
                      '%d checkpoints with %d mean crossing(s)'], ...
                      S.iters, S.spread, numel(v), S.crossings);
end
end

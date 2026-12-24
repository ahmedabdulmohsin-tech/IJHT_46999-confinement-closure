function [ok, tbl] = check_stationary(caseDir, tol)
%CHECK_STATIONARY  Has the plotted quantity stopped moving between checkpoints?
%
%   [ok, tbl] = figs.check_stationary(caseDir)      tol defaults to 0.5%
%
%   The steady residual of a duct Reynolds-stress computation decays roughly
%   like 1/iteration, so a linear-residual threshold like 1e-7 is unreachable
%   and reporting one would say nothing about whether the answer has settled.
%   The secondary flow is the slowest thing in this problem and the quantity
%   the paper reports, so convergence is judged on it directly: read U_s,max
%   and U_b at every written checkpoint and require the last two to agree.
%
%   Returns ok = false and the full history when they do not, so a caller can
%   refuse to plot rather than presenting a half-developed vortex pair.

if nargin < 2, tol = 0.005; end

d  = dir(caseDir);
tn = {d([d.isdir]).name};
tv = str2double(tn);
sel = ~isnan(tv) & tv > 0;
[tv, ord] = sort(tv(sel));
tn = tn(sel);  tn = tn(ord);
assert(numel(tn) >= 2, 'figs:tooFewCheckpoints', ...
   ['%s has %d written time(s). At least two are needed to show the ' ...
    'solution has stopped changing.'], caseDir, numel(tn));

Us = nan(numel(tn),1);  Ub = Us;
for i = 1:numel(tn)
    try
        r = foam.to_runstruct(caseDir, 'x', tn{i});
        Us(i) = r.UsMax;  Ub(i) = r.Ub;
    catch
        % a checkpoint written while the solver was killed mid-write
    end
end
rel = [NaN; abs(diff(Us))./max(abs(Us(2:end)), eps)];
tbl = table(tv(:), Us, Ub, rel, ...
            'VariableNames', {'time','UsMax','Ub','relChange'});

fin = find(isfinite(Us));
ok = numel(fin) >= 2 && rel(fin(end)) <= tol;
end

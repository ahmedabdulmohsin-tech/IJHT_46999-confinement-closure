function T = thermal_matrix(runRoot, dataRoot, outFile)
%THERMAL_MATRIX  The certified thermal data matrix, with provenance per row.
%
%   T = validation.thermal_matrix()
%
%   Every row carries what is needed to defend it: Reynolds number, wall-group
%   count, iteration count, thermal-gate imbalance, whether the case reached a
%   steady state, and the DNS target it is measured against. A row that fails
%   the thermal gate is written with its Nu blanked and its reason recorded; it
%   is never averaged in and never quietly dropped.
%
%   THE DNS TARGET. Modesti & Pirozzoli (2022) table 1, which builds Nu on the
%   MIXED-MEAN temperature theta_m. validation.nusselt weights T by U and so
%   computes theta_m too, making the two sides the same quantity. The theta
%   normalisation stored in the DNS files is the AREA average, 3-10% smaller;
%   taking the target from it inflates Nu_DNS by 2-11% and understates the
%   model's accuracy by the same amount. dnsio.read_thermal_duct recomputes
%   theta_m from the file and reports its agreement with the published value,
%   which is 1.7% or better on every sound case and 15% on plotyz_B.dat - the
%   one file the reader flags as defective.
%
%   THE Re_tau = 150 ONE-GROUP ROW IS NOT LIKE THE OTHERS. That case does not
%   reach a steady state; it limit-cycles with a period of about 4000
%   iterations. Its Nu is an average over whole periods and its uncertainty is
%   the cycle half-amplitude, which is a different kind of number from an
%   iterative floor. The steady column records which is which.

if nargin < 1 || isempty(runRoot),  runRoot  = '//wsl.localhost/Ubuntu/home/asus/run/duct'; end
if nargin < 2 || isempty(dataRoot), dataRoot = fullfile('data','SDT_Re2000','DUCT_DATA'); end
if nargin < 3 || isempty(outFile),  outFile  = fullfile('results','thermal_matrix.csv'); end

tags = {'A','B','C','D','E','F'};
rows = {};
for q = 1:numel(tags)
    t = tags{q};
    try
        D = dnsio.read_thermal_duct(t, dataRoot);
    catch ME
        fprintf('  DNS %s unavailable (%s)\n', t, ME.identifier); continue
    end
    for g = [1 2]
        if g == 1, nm = ['th_gg_' t]; else, nm = ['th_gg2_' t]; end
        M = local_case(fullfile(runRoot, nm));
        if isnan(D.NuPaper), err = NaN; else, err = 100*(M.Nu-D.NuPaper)/D.NuPaper; end
        rows(end+1,:) = {nm, D.Retau, D.RebPaper, g, M.iters, M.gate, M.cert, ...
                         D.NuPaper, M.Nu, M.amp, err, M.Tb, M.Us, M.class, M.note}; %#ok<AGROW>
    end
end
assert(~isempty(rows), 'validation:noCases', 'no thermal cases found under %s', runRoot);

T = cell2table(rows, 'VariableNames', {'case','Retau','Reb','wallGroups', ...
    'iterations','gate_pct','certified','Nu_DNS','Nu_model','Nu_amp_pct', ...
    'err_pct','theta_m_plus','Us_over_Ub','state','note'});

% ---- report ------------------------------------------------------------
fprintf('\n  THERMAL DATA MATRIX\n');
fprintf('  GGDH (c_theta = 0.22), C_B = 5, Pr = 1, Pr_t = 0.85, 120x120, [-1,1]^2\n');
fprintf('  target: Modesti & Pirozzoli (2022) JFM 941 A16, table 1, mixed-mean Nu\n');
fprintf('  gate: |Nu(wall gradient) / Nu(global balance) - 1| <= 2%%\n\n');
fprintf('  %-10s %6s %7s %4s %8s %8s %6s %8s %9s %7s %9s %7s\n', ...
        'case','Re_tau','Re_b','grp','iters','gate %','cert','Nu(DNS)','Nu(model)', ...
        '+/- %','err %','state');
fprintf('  %s\n', repmat('-',1,104));
for i = 1:height(T)
    fprintf('  %-10s %6d %7d %4d %8s %8s %6s %8.1f %9s %7s %9s %7s\n', ...
        T.case{i}, T.Retau(i), T.Reb(i), T.wallGroups(i), ...
        local_i(T.iterations(i)), local_f(T.gate_pct(i),'%+.3f'), ...
        local_yn(T.certified(i)), T.Nu_DNS(i), local_f(T.Nu_model(i),'%.3f'), ...
        local_f(T.Nu_amp_pct(i),'%.2f'), local_f(T.err_pct(i),'%+.2f'), ...
        T.state{i});
end
bad = find(~T.certified & T.iterations > 0);
if ~isempty(bad)
    fprintf('\n  NOT CERTIFIED - excluded from every reported comparison:\n');
    for i = reshape(bad,1,[])
        fprintf('    %-10s %s\n', T.case{i}, T.note{i});
    end
end

% ---- composition effect, only where BOTH configurations are certified ----
fprintf('\n  COMPOSITION EFFECT (2 wall groups vs 1 wall group)\n');
fprintf('  %-8s %8s %14s %11s %11s\n','Re_tau','Re_b','effect on Nu','err 1grp','err 2grp');
fprintf('  %s\n', repmat('-',1,58));
for q = 1:numel(tags)
    i1 = find(strcmp(T.case, ['th_gg_'  tags{q}]), 1);
    i2 = find(strcmp(T.case, ['th_gg2_' tags{q}]), 1);
    if isempty(i1) || isempty(i2) || ~T.certified(i1) || ~T.certified(i2), continue; end
    fprintf('  %-8d %8d %+13.2f%% %+10.2f%% %+10.2f%%\n', T.Retau(i1), T.Reb(i1), ...
        100*(T.Nu_model(i2)-T.Nu_model(i1))/T.Nu_model(i1), T.err_pct(i1), T.err_pct(i2));
end

d = fileparts(outFile);
if ~isempty(d) && ~isfolder(d), mkdir(d); end
writetable(T, outFile);
fprintf('\n  written: %s\n', outFile);
end

% =========================================================================
function M = local_case(d)
%LOCAL_CASE  Nu and its convergence character for one run.
%   The STEADY / CYCLE / TRANSIENT decision lives in validation.nu_series so
%   that this table and the figures cannot classify the same run differently.
S = validation.nu_series(d);
M = struct('Nu',S.Nu,'amp',S.amp,'gate',S.gate,'cert',S.certified, ...
           'iters',S.iters,'Tb',S.Tb,'Us',NaN, ...
           'steady',strcmp(S.class,'steady'),'class',S.class,'note',S.note);
if ~S.certified, return; end

% secondary-flow intensity at the last checkpoint
try
    s = foam.read_case(d);
    [yu,~,iy] = uniquetol(s.y,1e-7,'DataScale',1);
    [zu,~,iz] = uniquetol(s.z,1e-7,'DataScale',1);
    ny = numel(yu); nz = numel(zu); lin = sub2ind([ny nz],iy,iz);
    P = @(x) local_put(x,lin,ny,nz);
    U = P(s.U(:,1)); V = P(s.U(:,2)); W = P(s.U(:,3));
    dv = @(x) diff([x(1); 0.5*(x(1:end-1)+x(2:end)); x(end)]);
    dA = dv(yu(:))*dv(zu(:)).';
    M.Us = max(hypot(V(:),W(:)))/(sum(sum(dA.*U))/sum(dA(:)));
catch
end
end

function A = local_put(v,lin,ny,nz), A = zeros(ny,nz); A(lin) = v; end
function t = local_i(v), if v == 0, t = '-'; else, t = sprintf('%d', v); end, end
function t = local_f(v,f), if isnan(v), t = '-'; else, t = sprintf(f, v); end, end
function t = local_yn(b), if b, t = 'yes'; else, t = 'NO'; end, end

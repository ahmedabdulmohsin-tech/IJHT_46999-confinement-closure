function T = tab11_stats(errNew, errBase, names)
%TAB11_STATS  Table T11: paired non-parametric comparison against baselines.
%
%   With n ~ 8-12 cases the Wilcoxon test has low power. Effect size and the
%   confidence interval are reported FIRST and the p-value last, deliberately.
%   Reporting p alone at this sample size is not defensible.

nB = size(errBase,2);
rows = cell(nB,1);
for j = 1:nB
    d = errBase(:,j) - errNew(:);          % positive = new model is better
    n = numel(d);
    p = signrank(errNew(:), errBase(:,j));
    [~, ~, stats] = signrank(errNew(:), errBase(:,j));
    z = 0;
    if isfield(stats,'zval') && ~isempty(stats.zval), z = stats.zval; end
    r = abs(z)/sqrt(n);                    % effect size
    ci = bootci(2000, {@median, d}, 'Type','percentile');
    rows{j} = {names{j}, n, median(d), ci(1), ci(2), r, p};
end
T = cell2table(vertcat(rows{:}), 'VariableNames', ...
    {'Comparison','n_cases','median_delta_eps2','CI95_lo','CI95_hi','effect_size_r','wilcoxon_p'});
util.printf_table(T, fullfile('results','tables','T11_stats.csv'));

if any(T.n_cases < 10)
    fprintf(['\nNOTE: n < 10. Interpret the p-values with the effect sizes and ' ...
             'intervals, not on their own.\n']);
end
end

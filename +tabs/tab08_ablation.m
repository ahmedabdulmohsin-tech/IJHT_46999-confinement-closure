function T = tab08_ablation(runs)
%TAB08_ABLATION  Table T8: ablation matrix A1-A7.
%   runs : struct array with .variant .lambdaActive .multiWall .heatFlux
%                            .eps2_b .NuErr
T = struct2table(runs);
util.printf_table(T, fullfile('results','tables','T08_ablation.csv'));

% A1 is the load-bearing ablation - flag it explicitly
iFull = find(strcmpi(T.variant,'full'), 1);
iA1   = find(strcmpi(T.variant,'A1_LambdaZero'), 1);
if ~isempty(iFull) && ~isempty(iA1)
    d = T.eps2_b(iA1) - T.eps2_b(iFull);
    fprintf('\nA1 check: switching Lambda off changes eps2(b) by %+.4f\n', d);
    if abs(d) < 0.01
        warning('tabs:A1null', ...
          ['Turning Lambda off changed the error by only %.4f. On the plan''s own ' ...
           'falsification criteria that means the term does nothing and the ' ...
           'hypothesis is falsified. Do not bury this in an appendix.'], d);
    end
end
end

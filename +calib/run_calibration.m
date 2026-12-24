function out = run_calibration(cases, opts)
%RUN_CALIBRATION  Multi-start bounded least squares for the blocking constants.
%
%   Requires Optimization Toolbox (lsqnonlin) and, for the global search,
%   Global Optimization Toolbox (MultiStart). If the latter is absent the
%   function falls back to a random multi-start loop and SAYS SO rather than
%   quietly running a single local solve.

if nargin < 2, opts = struct(); end
if ~isfield(opts,'nStarts'), opts.nStarts = 24;   end
if ~isfield(opts,'model'),   opts.model   = 'SSG'; end
% CB alone by default - see calib.pack_params for why p and nExp are not free.
if ~isfield(opts,'freeParams'), opts.freeParams = {'CB'}; end

C0 = model.constants();
% p is a theoretical result, so the starting point uses the RDT-derived value
% rather than the placeholder that ships in model.constants.
if ~any(strcmp(opts.freeParams,'p'))
    [~, pv] = evalc('symderiv.solve_p_from_anchors()');
    C0.blocking.p = pv;
end
[x0, meta] = calib.pack_params(C0, opts.freeParams);
opts.C0 = C0;      % carry the fixed constants into every objective evaluation

fun = @(x) calib.objective(x, cases, opts);
lsqOpts = optimoptions('lsqnonlin', 'Display','iter', ...
    'MaxFunctionEvaluations', 5e3, 'FunctionTolerance', 1e-10);

% ---- single free parameter: bounded 1-D search -------------------------
% MultiStart exists for multimodal, multi-dimensional problems. With one
% bounded parameter and an objective the CB sweep showed to be smooth and
% single-peaked, a golden-section search is the appropriate tool: it needs
% ~15 evaluations instead of hundreds, and each evaluation here is a full
% algebraic-stress solve. It also avoids the parallel pool, which fails
% inside matlab -batch.
if isscalar(x0)
    fOpt = optimset('Display','iter','TolX',1e-3);
    ssq  = @(x) sum(fun(x).^2);
    [xBest, fBest] = fminbnd(ssq, meta.lb(1), meta.ub(1), fOpt);
    sols = [];
    out.method = 'fminbnd (golden section), single bounded parameter';
elseif ~isempty(ver('globaloptim'))
    prob = createOptimProblem('lsqnonlin','objective',fun,'x0',x0, ...
              'lb',meta.lb,'ub',meta.ub,'options',lsqOpts);
    % UseParallel is off: opening a pool inside matlab -batch fails, and the
    % objective is already a long serial solve.
    ms = MultiStart('UseParallel', false, 'Display','iter');
    [xBest, fBest, ~, ~, sols] = run(ms, prob, opts.nStarts);
    out.method = 'MultiStart + lsqnonlin';
else
    warning('calib:noGlobalOpt', ...
      'Global Optimization Toolbox not found - using a plain random multi-start.');
    rng(0);
    X0 = meta.lb.' + rand(opts.nStarts, numel(x0)).*(meta.ub-meta.lb).';
    X0(1,:) = x0.';
    xBest = x0; fBest = inf; sols = [];
    for s = 1:opts.nStarts
        [xs, fs] = lsqnonlin(fun, X0(s,:).', meta.lb, meta.ub, lsqOpts);
        if fs < fBest, fBest = fs; xBest = xs; end
    end
    out.method = 'random multi-start + lsqnonlin';
end

out.x      = xBest;
out.fval   = fBest;
out.names  = meta.names;
out.C      = calib.unpack_params(xBest, opts.freeParams, C0);
out.sols   = sols;
[~, aux]   = calib.objective(xBest, cases, opts);
out.cornerErr = aux.cornerErr;

fprintf('\nrun_calibration result:\n');
for i = 1:numel(meta.names)
    fprintf('  %-6s = %10.4f   [%.2f, %.2f]\n', meta.names{i}, xBest(i), meta.lb(i), meta.ub(i));
end
fprintf('  corner anchor error = %.4f\n', out.cornerErr);
if out.cornerErr > C0.anchor.cornerTol
    warning('calib:anchorViolated', ...
      ['Calibration drifted away from the RDT corner anchor (err %.3f > tol %.3f). ' ...
       'Raise opts.cornerWeight or accept that the data and the theory disagree - ' ...
       'but do not report the fit as RDT-derived if this warning fires.'], ...
       out.cornerErr, C0.anchor.cornerTol);
end
end

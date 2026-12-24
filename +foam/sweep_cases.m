function results = sweep_cases(specs, opts)
%SWEEP_CASES  Run a batch of OpenFOAM cases in parallel from MATLAB.
%   specs : struct array with .template, .caseDir, .subs, .solver, .nProc
if nargin < 2, opts = struct(); end
if ~isfield(opts,'useParallel'), opts.useParallel = true; end

n = numel(specs);
results(n) = struct('caseDir',[], 'ok',false, 'elapsed',NaN);

if opts.useParallel && ~isempty(ver('parallel'))
    parfor i = 1:n
        results(i) = local_one(specs(i));
    end
else
    for i = 1:n
        results(i) = local_one(specs(i));
    end
end
fprintf('sweep_cases: %d/%d succeeded\n', sum([results.ok]), n);
end

function r = local_one(s)
t0 = tic;
foam.write_case(s.template, s.caseDir, s.subs);
ok = foam.run_case(s.caseDir, s.solver, s.nProc);
r  = struct('caseDir', s.caseDir, 'ok', ok, 'elapsed', toc(t0));
end

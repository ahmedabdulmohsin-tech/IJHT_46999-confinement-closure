function [ok, log] = run_case(caseDir, solver, nProc, opts)
%RUN_CASE  Execute an OpenFOAM case from MATLAB via system().
%
%   MATLAB cannot solve 3-D unstructured RANS. This is fallback (4) in the
%   plan: drive the external solver, do not reimplement it.

if nargin < 3 || isempty(nProc), nProc = 1; end
if nargin < 4, opts = struct(); end
if ~isfield(opts,'foamBashrc'), opts.foamBashrc = getenv('FOAM_BASHRC'); end
if ~isfield(opts,'timeoutSec'), opts.timeoutSec = 0; end

assert(exist(caseDir,'dir')==7, 'foam:noCase','Missing case dir %s', caseDir);
pre = '';
if ~isempty(opts.foamBashrc)
    pre = sprintf('source "%s" >/dev/null 2>&1; ', opts.foamBashrc);
end

if nProc > 1
    cmd = sprintf('%scd "%s" && decomposePar -force > log.decomposePar 2>&1 && mpirun -np %d %s -parallel > log.%s 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1', ...
                  pre, caseDir, nProc, solver, solver);
else
    cmd = sprintf('%scd "%s" && %s > log.%s 2>&1', pre, caseDir, solver, solver);
end
if opts.timeoutSec > 0
    cmd = sprintf('timeout %d bash -lc %s', opts.timeoutSec, escape(cmd));
else
    cmd = sprintf('bash -lc %s', escape(cmd));
end

[status, log] = system(cmd);
ok = (status == 0);
if ~ok
    warning('foam:runFailed', 'Solver %s failed in %s (status %d). Check log.%s.', ...
            solver, caseDir, status, solver);
end
end

function s = escape(c), s = ['"' strrep(c,'"','\"') '"']; end

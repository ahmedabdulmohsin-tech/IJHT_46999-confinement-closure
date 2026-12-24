function cfg = duct_config(varargin)
%DUCT_CONFIG  Default configuration for the 2-D rectangular-duct RSM solver.
%
%   cfg = solver1d2d.duct_config('AR',1,'Retau',1000,'blocking',true)
%
%   AR is the half-width / half-height ratio, so AR = 1 is the square duct.
%   The solver works on ONE QUADRANT: y in [0,1] and z in [0,AR], with solid
%   walls at y = 0 and z = 0 and symmetry planes at y = 1 and z = AR. That is
%   the same quadrant the KTH and Sapienza DNS are published on, so no
%   mirroring is needed to compare.

p = inputParser;
addParameter(p, 'AR',        1,      @(x) isnumeric(x) && x >= 1);
addParameter(p, 'Retau',     1000,   @(x) isnumeric(x) && x > 0);
addParameter(p, 'ny',        96,     @(x) isnumeric(x) && x > 8);
addParameter(p, 'nz',        [],     @(x) isempty(x) || isnumeric(x));
addParameter(p, 'stretch',   2.2,    @isnumeric);   % tanh clustering strength
addParameter(p, 'model',     'SSG',  @(s) any(strcmpi(s,{'LRR','SSG'})));
addParameter(p, 'blocking',  true,   @islogical);
addParameter(p, 'secondary', true,   @islogical);   % solve the omega_x equation
addParameter(p, 'nFreeze',   200,    @isnumeric);   % iterations before the
                                                    % secondary flow is released
addParameter(p, 'maxIter',   30000,  @isnumeric);
% 1e-6 is NOT tight enough here and produced a FALSE CONVERGENCE that changed
% a published-quality number. Warm-starting the no-blocking case from the
% blocking solution let the residual dip below 1e-6 after 171 iterations while
% the field was still evolving; the solver stopped and reported
% Us_max/Ub = 0.0391. Run to 1e-8 and the same case takes 3017 iterations and
% lands on 0.01438 - identical to a cold start, so the solution IS unique and
% 0.0391 was an artefact of the stopping criterion. Do not loosen this.
addParameter(p, 'tol',       1e-8,   @isnumeric);
addParameter(p, 'relax',     0.3,    @isnumeric);   % stresses / eps
addParameter(p, 'relaxPsi',  0.05,   @isnumeric);   % streamfunction
addParameter(p, 'relaxOmx',  0.05,   @isnumeric);   % streamwise vorticity
addParameter(p, 'verbose',   true,   @islogical);
addParameter(p, 'realizEvery', 10,   @isnumeric);
addParameter(p, 'constants', model.constants(), @isstruct);
% Warm start. Pass a previous duct_rsm output to begin from its field instead
% of the mixing-length guess. The no-blocking baseline does not converge from
% a cold start - the secondary flow keeps drifting - but continuation from a
% converged blocking solution with CB ramped down reaches a fixed point.
% Only the state is taken; nothing about the closure changes.
addParameter(p, 'warmStart', [], @(x) isempty(x) || isstruct(x));
parse(p, varargin{:});
cfg = p.Results;

% Default spanwise resolution keeps the cell aspect ratio near one by giving
% the wider direction proportionally more points.
if isempty(cfg.nz)
    cfg.nz = max(16, round(cfg.ny * min(cfg.AR, 6)));
end
end

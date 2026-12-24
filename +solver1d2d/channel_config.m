function cfg = channel_config(varargin)
%CHANNEL_CONFIG  Default configuration for the 1-D plane-channel RSM solver.
%
%   cfg = solver1d2d.channel_config('Retau',550,'model','SSG','blocking',true)

p = inputParser;
addParameter(p, 'Retau',     550,     @(x) isnumeric(x) && x > 0);
addParameter(p, 'N',         201,     @(x) isnumeric(x) && x > 20);
addParameter(p, 'stretch',   2.6,     @isnumeric);   % tanh clustering strength
addParameter(p, 'model',     'SSG',   @(s) any(strcmpi(s,{'LRR','SSG'})));
addParameter(p, 'blocking',  true,    @islogical);
addParameter(p, 'maxIter',   40000,   @isnumeric);
addParameter(p, 'tol',       1e-7,    @isnumeric);
addParameter(p, 'relax',     0.05,    @isnumeric);
addParameter(p, 'verbose',   true,    @islogical);
addParameter(p, 'realizEvery', 50,   @isnumeric);
% DIAGNOSTIC, default OFF so every existing result is unchanged.
% The dissipation tensor in this solver is elliptic-blended but the
% pressure-strain is not: phi = phi^h + phi_B applies the homogeneous SSG/LRR
% term at full strength down to the wall, where its Rotta return-to-isotropy
% erases the near-wall anisotropy. EB-RSM instead uses
%   phi*_ij = (1-alpha^3) phi^w_ij + alpha^3 phi^h_ij.
% Setting this true damps phi^h by alpha^3 so phi_B is left to act alone at
% the wall. This CHANGES THE MODEL, not just the numerics - it is here to
% measure how much of the R11 deficit that structure accounts for, and must
% not be switched on by default without a decision recorded in the plan.
% Now DEFAULT ON. The homogeneous part must be alpha^3-weighted: that is what
% EB-RSM does (Phi = (1-f^3)Phi^W + f^3 Phi^H, verified against the v2306
% source), and leaving phi^h at full strength on top of phi_B double-counts
% the near-wall region and lets the Rotta term erase the anisotropy that the
% blocking term exists to create. Set false only to reproduce the old,
% inconsistent formulation.
addParameter(p, 'blendPhiH', true,   @islogical);
addParameter(p, 'constants', model.constants(), @isstruct);
parse(p, varargin{:});
cfg = p.Results;
end

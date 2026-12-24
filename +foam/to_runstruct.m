function r = to_runstruct(caseDir, label, timeName)
%TO_RUNSTRUCT  Put an OpenFOAM duct case into the schema the figures expect.
%
%   r = foam.to_runstruct(caseDir, label)
%
%   The figure functions were written against solver1d2d.duct_rsm output. This
%   adapter lets them draw an OpenFOAM run instead, so the same panel can show
%   the MATLAB reference solver and the OpenFOAM implementation side by side -
%   which is the whole point of the WP6 cross-verification.
%
%   Convergence is reported, never assumed: .converged and .residual are taken
%   from the solver log, so figs.fig05_secondary can refuse to draw a run that
%   is still evolving rather than presenting a half-developed secondary flow.

if nargin < 2 || isempty(label), [~, label] = fileparts(caseDir); end
if nargin < 3, timeName = ''; end

s = foam.read_case(caseDir, timeName);

r.label = label;
r.y = s.y;   r.z = s.z;
r.U = s.U(:,1);  r.V = s.U(:,2);  r.W = s.U(:,3);
r.Us = s.Us;
r.R = s.R;   r.k = s.k;   r.eps = s.eps;
r.time = s.time;
for f = {'alphaEB','Lambda','alphaEB0','alphaEB1'}
    if isfield(s, f{1}), r.(f{1}) = s.(f{1}); end
end

% Area-weighted bulk velocity. The mesh is graded, so a plain mean over cells
% would weight the near-wall cells far too heavily and understate U_b.
w = local_weights(s.y, s.z);
r.Ub = sum(w.*r.U)/sum(w);
r.UsMax = max(r.Us);
r.UsMax_over_Ub = r.UsMax / r.Ub;

[r.converged, r.residual, r.iters] = local_logstate(caseDir);
end

% ----------------------------------------------------------------------
function w = local_weights(y, z)
yu = unique(round(y,10));  zu = unique(round(z,10));
dy = local_dv(yu);  dz = local_dv(zu);
[~, iy] = ismember(round(y,10), yu);
[~, iz] = ismember(round(z,10), zu);
w = dy(iy(:)).*dz(iz(:));
end

function d = local_dv(v)
v = v(:);  e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)];
d = diff(e);
end

function [conv, res, its] = local_logstate(caseDir)
conv = false;  res = NaN;  its = NaN;
L = fullfile(caseDir, 'log.simpleFoam');
if ~isfile(L), return; end
txt = fileread(L);
its  = numel(strfind(txt, sprintf('\nTime = ')));
conv = contains(txt, 'SIMPLE solution converged');
% Largest of the last reported initial residuals over the solved fields: a run
% is only as converged as its worst equation.
res = 0;
for f = {'Ux','Uy','Uz','p','Rxx','Ryy','Rzz','Rxy','Rxz','Ryz','epsilon'}
    t = regexp(txt, ['Solving for ' f{1} ',\s*Initial residual = ([0-9.eE+-]+)'], ...
               'tokens');
    if ~isempty(t), res = max(res, str2double(t{end}{1})); end
end
if res == 0, res = NaN; end
end

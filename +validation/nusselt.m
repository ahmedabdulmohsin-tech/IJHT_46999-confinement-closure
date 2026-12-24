function N = nusselt(caseDir, timeName, opts)
%NUSSELT  Nusselt number for the heated periodic duct, by two routes.
%
%   N = validation.nusselt(caseDir)
%
%   CONFIGURATION. Uniform volumetric source qVol with isothermal walls
%   (T_w = 0). With the bulk temperature
%
%       T_b = int(U T dA) / int(U dA)
%
%   and hydraulic diameter D_h, the Nusselt number reduces to a PROPERTY-FREE
%   form, because the conductivity cancels between h and lambda:
%
%       Nu = h D_h / lambda = D_h <dT/dn>_wall / T_b
%
%   TWO INDEPENDENT ROUTES, AND WHY BOTH ARE COMPUTED.
%     (1) DIRECT: <dT/dn> from the wall-adjacent temperature gradient,
%         perimeter-averaged with each wall weighted by its length.
%     (2) BALANCE: at steady state the walls must remove exactly what the
%         volume generates, qVol*A = alpha_lam * P * <dT/dn>, hence
%         <dT/dn> = qVol*A/(alpha_lam*P).
%
%   Route (2) is exact at convergence and involves no near-wall differencing;
%   route (1) is what a solver actually resolves. Their disagreement is the
%   THERMAL CERTIFICATION GATE, and it plays the same role for the energy
%   equation that the exact force balance mean|tau_w| = |dp/dx|A/P = 1 plays
%   for momentum. A case that fails it is excluded by name, never averaged in.
%
%   qVol only sets the scale of T and cancels from Nu, so it is a numerical
%   convenience and not a modelling parameter.

if nargin < 2, timeName = ''; end
if nargin < 3, opts = struct(); end
if ~isfield(opts,'tol'), opts.tol = 2; end        % percent, as for momentum

if isempty(timeName)
    s = foam.read_case(caseDir);
else
    s = foam.read_case(caseDir, timeName);
end
assert(isfield(s,'T') && ~isempty(s.T), 'validation:noT', ...
    ['No temperature field in %s. This case was not run with ' ...
     'confinementThermalFoam.'], caseDir);

tp   = local_dict(fullfile(caseDir,'constant','transportProperties'));
nu   = tp.nu;  Pr = tp.Pr;  qVol = tp.qVol;
alph = nu/Pr;                                     % molecular thermal diffusivity

[yu,~,iy] = uniquetol(s.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(s.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
P2 = @(v) local_put(v, lin, ny, nz);
U = P2(s.U(:,1));  T = P2(s.T);
dy = local_dv(yu); dz = local_dv(zu); dA = dy*dz.';

% GEOMETRY. The duct is [-1,1]^2 by construction. Cell centres alone cannot
% determine the half-width (the wall half-cells are not recoverable from
% centres), so it is stated here and checked below - exactly as the exact force
% balance does elsewhere in this project.
hy = 1; hz = 1;
assert(yu(1) > -hy && yu(end) < hy && zu(1) > -hz && zu(end) < hz, ...
    'validation:geometry', 'cell centres fall outside the assumed [-1,1]^2 duct');
A  = 4*hy*hz;  Per = 4*(hy+hz);  Dh = 4*A/Per;

% bulk temperature, velocity-weighted
N.Tb = sum(sum(dA.*U.*T)) / sum(sum(dA.*U));

% ---- route 1: resolved wall gradient, walls weighted by LENGTH ----------
% WALL-TO-FIRST-CELL-CENTRE DISTANCE. The duct is [-1,1]^2, so that distance
% is yu(1)+1 at the bottom wall and 1-yu(end) at the top - exactly the form
% the exact force balance uses elsewhere in this project. It is NOT dy(1)/2:
% local_dv returns HALF the first cell width for the first entry, and using it
% here overestimates the wall flux by ~93% on this graded mesh. Verified
% against the analytic Poisson solution in the pure-conduction case.
% FIRST-ORDER wall gradient, which is what OpenFOAM's snGrad evaluates for a
% fixedValue patch: (T_1 - T_w)*deltaCoeff with deltaCoeff = 1/(wall-to-centre
% distance). Reconstructing it any other way cannot reproduce the discrete wall
% flux, so a quadratic fit is not an improvement here - it was tried and made
% the balance worse and inconsistent across cases.
%
% The distance is yu(1)+hy, NOT dy(1)/2: local_dv's first entry is half the
% centre-to-centre spacing and overstates the wall distance by 3.6% on this
% graded mesh, which showed up as a uniform -3.44% imbalance across three cases
% whose bulk temperatures differ fourfold.
gb = T(1,:).'   ./(yu(1) + hy);
gt = T(end,:).' ./(hy - yu(end));
gl = T(:,1)     ./(zu(1) + hz);
gr = T(:,end)   ./(hz - zu(end));
num = sum(abs(gb).*dz) + sum(abs(gt).*dz) + sum(abs(gl).*dy) + sum(abs(gr).*dy);
N.gradDirect = num / (2*sum(dz) + 2*sum(dy));

% ---- route 2: exact global balance -------------------------------------
N.gradBalance = qVol*A / (alph*Per);

% ---- the two Nusselt numbers and the gate ------------------------------
N.NuDirect  = Dh * N.gradDirect  / N.Tb;
N.NuBalance = Dh * N.gradBalance / N.Tb;
N.imbalance = 100*(N.gradDirect/N.gradBalance - 1);
N.certified = abs(N.imbalance) <= opts.tol;
N.Dh = Dh; N.time = s.time; N.qVol = qVol; N.Pr = Pr; N.nu = nu;
N.Retau = 1/nu;

fprintf('  %-26s t=%-8s Nu(direct) %8.3f  Nu(balance) %8.3f  imb %+7.3f%%  %s\n', ...
        local_name(caseDir), s.time, N.NuDirect, N.NuBalance, N.imbalance, ...
        local_tern(N.certified,'CERTIFIED','NOT CERTIFIED'));
end

% =========================================================================
function d = local_dict(f)
txt = fileread(f);
d = struct();
for key = {'nu','Pr','Prt','qVol','cTheta'}
    m = regexp(txt, ['(?m)^\s*' key{1} '\s+([0-9.eE+-]+)\s*;'], 'tokens', 'once');
    if ~isempty(m), d.(key{1}) = str2double(m{1}); end
end
for key = {'nu','Pr','qVol'}
    assert(isfield(d,key{1}), 'validation:missingKey', ...
        '%s not found in %s', key{1}, f);
end
end

function A = local_put(v, lin, ny, nz), A = zeros(ny,nz); A(lin) = v; end
function d = local_dv(v)
v = v(:); e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)]; d = diff(e);
end
function n = local_name(p)
p = char(p); k = find(p=='/' | p=='\', 1, 'last');
if isempty(k), n = p; else, n = p(k+1:end); end
end
function o = local_tern(c,a,b), if c, o = a; else, o = b; end, end

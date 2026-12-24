function dns = to_apriori_struct(caseID, dataRoot)
%TO_APRIORI_STRUCT  Assemble everything the a priori test needs from DNS.
%
%   dns = dnsio.to_apriori_struct('SD_Re1000')
%
%   Builds, from measured DNS only:
%     .R      [N x 6] Reynolds stresses, Voigt, in u_tau^2
%     .k      [N x 1] 0.5 R_ii
%     .eps    [N x 1] dissipation rate, from the published budget file
%     .S      [N x 6] mean strain      from the DNS velocity field
%     .Om     [N x 3] mean rotation    from the DNS velocity field
%     .alpha  [N x 1] elliptic-blending scalar, all walls
%     .alphaW [N x W] one blending scalar per wall direction
%     .n      [N x 3 x W] blocking directions, from grad(alpha_w)
%     .y, .z, .ny, .nz
%
%   NOTHING HERE IS GUESSED. Each field is either read from a named column of
%   a published file or computed from those columns by a stated operation. The
%   previous version of this function raised 'dnsio:mapNotImplemented' rather
%   than let anyone assume a mapping, which was the right default; this
%   replaces it with an explicit one, per dataset.
%
%   alpha is not a DNS quantity - it is a model variable. It is obtained by
%   solving the same elliptic-blending equation the solvers use,
%   alpha - div(L^2 grad alpha) = 1, on the DNS grid using the DNS k and eps.
%   That is standard practice for a priori testing of an elliptically blended
%   closure and is stated here so it is never mistaken for measured data.

if nargin < 2 || isempty(dataRoot), dataRoot = 'data'; end

D = dnsio.load_case(caseID, dataRoot);
assert(isfield(D,'ny') && isfield(D,'nz'), 'dnsio:notCrossPlane', ...
  ['to_apriori_struct currently supports cross-plane duct cases only; ' ...
   '"%s" is %s.'], caseID, D.geometry);

ny = D.ny;  nz = D.nz;  N = ny*nz;
y  = reshape(D.y, ny, nz);   z = reshape(D.z, ny, nz);
yv = y(:,1);                 zv = z(1,:).';

% The DNS quadrant is published on [-1,0]; shift to [0,AR] so the wall sits at
% zero and the grid matches the solver convention.
ARd = max(abs(zv));
yv  = yv + 1;   zv = zv + ARd;
g   = local_geom(yv, zv);

dns.y = repmat(yv, 1, nz);  dns.y = dns.y(:);
dns.z = repmat(zv.', ny, 1); dns.z = dns.z(:);
dns.ny = ny;  dns.nz = nz;  dns.caseID = caseID;

% Cell areas, for AREA-WEIGHTED cross-section averages. The reference papers
% define their correlation coefficient as an average over the duct
% cross-section; on a wall-clustered DNS grid a plain average over points is a
% different quantity, because it weights by local cell density instead of by
% area. Without these weights the correlation is not comparable with the
% published values - see apriori.correlation_Cij.
dy = local_cellsize(yv);
dz = local_cellsize(zv);
dns.area = reshape(dy(:) * dz(:).', [], 1);

dns.R = D.R;
dns.k = max(D.k, 1e-12);

% ---- dissipation: from the published budget, not modelled ---------------
% UNITS. The budget is normalised by rhowall*utau^3/deltav, i.e. wall units,
% while y and z are in half-heights. Mixing the two makes the elliptic length
% scale L = CL*k^1.5/eps come out in VISCOUS lengths and then get used as if
% it were in half-heights - it lands at O(5) on a domain of size 1, the
% blending equation becomes diffusion-dominated, and alpha is pinned near 0
% everywhere instead of relaxing to 1 in the core.
% Convert once, here: eps_outer = eps^+ * Re_tau, so k, eps and lengths are
% all in the u_tau / h system the solvers use.
dns.eps   = local_eps_from_budget(caseID, dataRoot, D) * D.Retau;
dns.Retau = D.Retau;

% ---- mean strain and rotation from the DNS velocities -------------------
[Uy, Uz] = local_grad(g, D.U);
[Vy, Vz] = local_grad(g, D.V);
[Wy, Wz] = local_grad(g, D.W);
G = zeros(3,3,N);
G(1,2,:) = Uy;  G(1,3,:) = Uz;
G(2,2,:) = Vy;  G(2,3,:) = Vz;
G(3,2,:) = Wy;  G(3,3,:) = Wz;
[dns.S, dns.Om] = util.gradients_from_U(G);

% ---- elliptic blending on the DNS grid ----------------------------------
C  = model.constants();
nu = 1/max(D.Retau,1);                      % outer units, u_tau = h = 1
L  = C.eps.CL * max( dns.k.^1.5./dns.eps, ...
                     C.eps.Ceta*( nu^3 ./ dns.eps ).^0.25 );
isW  = false(ny,nz);  isW(1,:) = true;  isW(:,1) = true;
isWY = false(ny,nz);  isWY(1,:) = true;
isWZ = false(ny,nz);  isWZ(:,1) = true;

dns.alpha  = local_alpha(g, L, find(isW),  N);
aY         = local_alpha(g, L, find(isWY), N);
aZ         = local_alpha(g, L, find(isWZ), N);
dns.alphaW = [aY, aZ];

nW = zeros(N,3,2);
[ay, az] = local_grad(g, aY);  m = sqrt(ay.^2+az.^2) + 1e-30;
nW(:,2,1) = ay./m;  nW(:,3,1) = az./m;
[by, bz] = local_grad(g, aZ);  m = sqrt(by.^2+bz.^2) + 1e-30;
nW(:,2,2) = by./m;  nW(:,3,2) = bz./m;
dns.n = nW;
end

% =========================================================================
function e = local_eps_from_budget(caseID, dataRoot, D)
%LOCAL_EPS_FROM_BUDGET  eps = 0.5*(eps_11 + eps_22 + eps_33) from the
%   Sapienza budget file. Columns are fixed by readme_budgets.txt:
%     11 dissipation_11, 12 dissipation_22, 13 dissipation_33
%   normalised by rhowall*utau^3/deltav, i.e. wall units, matching R.
f = fullfile(dataRoot, caseID, 'budgetsyz_ret1000.dat');
if exist(f,'file') ~= 2
    error('dnsio:noBudget', ...
      ['%s not found. The a priori test needs a MEASURED dissipation rate; ' ...
       'do not substitute a modelled one.'], f);
end
A = readmatrix(f, 'FileType','text', 'NumHeaderLines',1);
assert(size(A,2) >= 13, 'dnsio:badBudget', ...
    'Budget file has %d columns, expected >= 13.', size(A,2));
eB = 0.5*sum(abs(A(:,11:13)), 2);          % magnitudes; budget sign is a sink

nB = round(sqrt(size(A,1)));
assert(nB*nB == size(A,1), 'dnsio:badBudgetShape', ...
    'Budget file has %d rows, not a square grid.', size(A,1));

% budget grid is 512x512, the statistics grid 256x256 - interpolate onto the
% statistics grid rather than the other way round, so the reference field is
% never coarsened to suit the model.
yB = reshape(A(:,1), nB, nB);  zB = reshape(A(:,2), nB, nB);
F  = scatteredInterpolant(yB(:), zB(:), eB, 'linear', 'nearest');
e  = max(F(D.y, D.z), 1e-12);
end

function d = local_cellsize(x)
%LOCAL_CELLSIZE  Midpoint cell widths for a 1-D non-uniform node set.
x = x(:);
f = [x(1); 0.5*(x(1:end-1)+x(2:end)); x(end)];   % cell faces
d = diff(f);
end

function g = local_geom(y, z)
g.ny = numel(y);  g.nz = numel(z);  g.N = g.ny*g.nz;
g.y = y;  g.z = z;
g.dym = [0; diff(y)];  g.dyp = [diff(y); 0];
g.dzm = [0; diff(z)];  g.dzp = [diff(z); 0];
g.id  = reshape(1:g.N, g.ny, g.nz);
end

function [fy, fz] = local_grad(g, f)
F  = reshape(f, g.ny, g.nz);
fy = zeros(g.ny, g.nz);  fz = zeros(g.ny, g.nz);
fy(2:end-1,:) = (F(3:end,:) - F(1:end-2,:)) ./ (g.y(3:end) - g.y(1:end-2));
fy(1,:)   = (F(2,:)   - F(1,:))     / (g.y(2)-g.y(1));
fy(end,:) = (F(end,:) - F(end-1,:)) / (g.y(end)-g.y(end-1));
fz(:,2:end-1) = (F(:,3:end) - F(:,1:end-2)) ./ (g.z(3:end) - g.z(1:end-2)).';
fz(:,1)   = (F(:,2)   - F(:,1))     / (g.z(2)-g.z(1));
fz(:,end) = (F(:,end) - F(:,end-1)) / (g.z(end)-g.z(end-1));
fy = fy(:);  fz = fz(:);
end

function a = local_alpha(g, L, wallIdx, N)
%LOCAL_ALPHA  alpha - L^2 lap(alpha) = 1, alpha = 0 on wallIdx,
%   zero normal gradient on every other boundary.
%
%   Assembled as  alpha/L^2 - lap(alpha) = 1/L^2 : unit diffusivity, with
%   1/L^2 as the linear sink and the source. NOT alpha - div(L^2 grad alpha),
%   which differs by grad(L^2).grad(alpha) and, because L varies by orders of
%   magnitude across the buffer layer, put alpha roughly half its correct
%   value there when checked against OpenFOAM's own EB-RSM.
%   Manceau (2015) IJHFF 51:195-220 Eq. C.8.
ny = g.ny;  nz = g.nz;  id = g.id;
Gam = ones(size(L));
invL2 = 1 ./ max(L.^2, 1e-30);
iL = reshape(invL2, ny, nz);
isWall = false(ny,nz);  isWall(wallIdx) = true;
isBnd  = false(ny,nz);
isBnd(1,:) = true; isBnd(ny,:) = true; isBnd(:,1) = true; isBnd(:,nz) = true;
isNeu  = isBnd & ~isWall;

ii = (2:ny-1).';  jj = 2:nz-1;
dym = reshape(g.dym(ii),[],1);  dyp = reshape(g.dyp(ii),[],1);
dzm = reshape(g.dzm(jj),1,[]);  dzp = reshape(g.dzp(jj),1,[]);
dyc = 0.5*(dym+dyp);            dzc = 0.5*(dzm+dzp);

Gm = reshape(Gam, ny, nz);  Gc = Gm(ii,jj);
aS = 0.5*(Gc+Gm(ii-1,jj))./(dym.*dyc);
aN = 0.5*(Gc+Gm(ii+1,jj))./(dyp.*dyc);
aW = 0.5*(Gc+Gm(ii,jj-1))./(dzm.*dzc);
aE = 0.5*(Gc+Gm(ii,jj+1))./(dzp.*dzc);
aP = aS+aN+aW+aE+iL(ii,jj);

p = id(ii,jj);
I = [p(:);p(:);p(:);p(:);p(:)];
J = [reshape(id(ii-1,jj),[],1); reshape(id(ii+1,jj),[],1); ...
     reshape(id(ii,jj-1),[],1); reshape(id(ii,jj+1),[],1); p(:)];
S = [-aS(:); -aN(:); -aW(:); -aE(:); aP(:)];

pW = find(isWall);
I = [I;pW]; J=[J;pW]; S=[S;ones(numel(pW),1)];

pS = find(isNeu);  [si,sj] = ind2sub([ny nz], pS);
qi = si; qj = sj;
qi(si==1) = 2;  qi(si==ny) = ny-1;
r = (si~=1)&(si~=ny);
qj(r & sj==1) = 2;  qj(r & sj==nz) = nz-1;
qS = id(sub2ind([ny nz], qi, qj));
I=[I;pS;pS]; J=[J;pS;qS]; S=[S;ones(numel(pS),1);-ones(numel(pS),1)];

b = zeros(N,1);  b(id(ii,jj)) = iL(ii,jj);
a = min(max(sparse(I,J,S,N,N)\b, 0), 1);
end

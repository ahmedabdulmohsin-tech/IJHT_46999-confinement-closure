function S = export_duct_results(runRoot, outFile)
%EXPORT_DUCT_RESULTS  Freeze the OpenFOAM duct results into the repository.
%
%   S = validation.export_duct_results()
%
%   WHY THIS EXISTS.
%   The OpenFOAM cases live outside the repository (on the WSL filesystem) and
%   are recreated by scripts. The acceptance harness must not depend on a
%   directory that may or may not be present, and it must not silently fall
%   back to a different solver when it is absent. This writes one file,
%   results/duct_summary.mat, holding every number the gates need together with
%   the provenance of each - case path, iteration count, and the coefficients
%   the run actually used, read back from its own turbulenceProperties rather
%   than assumed.
%
%   IT ALSO REPLACES A WRONG SOURCE. G5's secondary-flow error was previously
%   taken from matlab/+solver1d2d/duct_rsm.m, a 2-D solver that has not been
%   validated against anything. The OpenFOAM result is the authoritative one:
%   its closure reduces to OpenFOAM's own EB-RSM to within 0.5% cell-for-cell.
%   The two disagree (0.296 vs 0.489), so which is quoted matters even though
%   both fail the criterion.
%
%   Every entry is refused unless the run reached the common iteration count,
%   so a half-converged case cannot enter the harness looking converged.

if nargin < 1 || isempty(runRoot)
    runRoot = '//wsl.localhost/Ubuntu/home/asus/run/duct';
end
if nargin < 2 || isempty(outFile)
    outFile = fullfile('results','duct_summary.mat');
end
tReq = 8000;

% ---- DNS reference, computed not quoted -------------------------------
D   = dnsio.load_case('SD_Re1000');
UbD = 19.0757;                       % u/ubulk and u/utau* both present; ratio
n   = round(sqrt(numel(D.y)));
[YD, ZD, RD] = local_dnsgrid(D, n);
ii  = 3:n-2;
aD  = RD(:,:,2) - RD(:,:,3);
vwD = RD(:,:,6);
[~, icD] = min(D.y.^2 + D.z.^2);
dns = struct( ...
    'Ub',    UbD, ...
    'Ucl',   D.U(icD)*UbD, ...
    'R11',   max(D.R(:,1)), ...
    'k',     max(0.5*sum(D.R(:,1:3),2)), ...
    'Us',    max(hypot(D.V,D.W))*UbD, ...
    'aniso', max(abs(reshape(aD(ii,ii),[],1))), ...
    'vw',    max(abs(reshape(vwD(ii,ii),[],1))), ...
    'case',  'SD_Re1000', ...
    'ref',   'Pirozzoli, Modesti, Orlandi & Grasso (2018) JFM 840:631-655');

% ---- every case we might need -----------------------------------------
want = {'kOmegaSST','LRR','SSG','EBRSM','reduce','base','calib2', ...
        'cb_1p274','cb_3p2','cb_5p0','cb_6p5','cb_8p152', ...
        'gci_80','gci_180','re2041'};

name = {}; CB = []; pC = []; nGrp = []; tEnd = {};
Ub = []; Ucl = []; R11 = []; kmax = []; Us = []; aniso = []; vw = []; nCell = [];
skipped = {};
for i = 1:numel(want)
    cd_ = [runRoot '/' want{i}];
    try
        s = foam.read_case(cd_);
    catch
        skipped{end+1,1} = sprintf('%s: unreadable', want{i}); %#ok<AGROW>
        continue
    end
    if str2double(s.time) ~= tReq
        skipped{end+1,1} = sprintf('%s: at t=%s, not %d', want{i}, s.time, tReq); %#ok<AGROW>
        continue
    end
    [cb, pc, ng] = local_coeffs(cd_);
    m = local_metrics(s);
    name{end+1,1}=want{i}; CB(end+1,1)=cb; pC(end+1,1)=pc; nGrp(end+1,1)=ng; %#ok<AGROW>
    tEnd{end+1,1}=s.time; nCell(end+1,1)=numel(s.y); %#ok<AGROW>
    Ub(end+1,1)=m.Ub; Ucl(end+1,1)=m.Ucl; R11(end+1,1)=m.R11; %#ok<AGROW>
    kmax(end+1,1)=m.k; Us(end+1,1)=m.Us; aniso(end+1,1)=m.aniso; vw(end+1,1)=m.vw; %#ok<AGROW>
end

T = table(name, CB, pC, nGrp, nCell, tEnd, Ub, Ucl, R11, kmax, Us, aniso, vw, ...
    'VariableNames', {'case','CB','p','wallGroups','cells','time', ...
                      'Ub','Ucl','R11','kmax','Us','aniso','vw'});

S.table   = T;
S.dns     = dns;
S.tRequired = tReq;
S.runRoot = runRoot;
S.skipped = skipped;
S.created = datetime('now');
S.note    = ['Authoritative duct results. G5 must be taken from here, not ' ...
             'from solver1d2d.duct_rsm, which is unvalidated.'];

if ~exist('results','dir'), mkdir('results'); end
save(outFile, '-struct', 'S');
fprintf('export_duct_results: %d cases written to %s\n', height(T), outFile);
if ~isempty(skipped)
    fprintf('  skipped:\n');  fprintf('    %s\n', skipped{:});
end
end

% ----------------------------------------------------------------------
function [cb, pc, ng] = local_coeffs(cd_)
%LOCAL_COEFFS  Read back what the run ACTUALLY used, never assume.
cb = NaN; pc = NaN; ng = NaN;
f = fullfile(cd_, 'constant', 'turbulenceProperties');
if ~isfile(f), return; end
txt = fileread(f);
g = @(k) local_num(txt, k);
cb = g('CB');  pc = g('pComp');
t = regexp(txt, 'wallGroups\s*\((.*?)\)\s*;', 'tokens', 'once', 'dotall');
if ~isempty(t), ng = numel(strfind(t{1}, '(')); end
end

function v = local_num(txt, key)
t = regexp(txt, ['\n\s*' key '\s+([0-9.eE+-]+)\s*;'], 'tokens', 'once');
if isempty(t), v = NaN; else, v = str2double(t{1}); end
end

function m = local_metrics(s)
[yu,~,iy] = uniquetol(s.y, 1e-7, 'DataScale', 1);
[zu,~,iz] = uniquetol(s.z, 1e-7, 'DataScale', 1);
ny = numel(yu); nz = numel(zu);
lin = sub2ind([ny nz], iy, iz);
YY = zeros(ny,nz); YY(lin)=s.y;  ZZ = zeros(ny,nz); ZZ(lin)=s.z;
A  = zeros(ny,nz); A(lin)=s.R(:,2)-s.R(:,3);
V  = zeros(ny,nz); V(lin)=s.R(:,6);
a = find(YY(:,1)<=0); b = find(ZZ(1,:)<=0);
a = a(3:end); b = b(3:end);
dy = diff([yu(1); 0.5*(yu(1:end-1)+yu(2:end)); yu(end)]);
dz = diff([zu(1); 0.5*(zu(1:end-1)+zu(2:end)); zu(end)]);
w  = dy(iy).*dz(iz);
[~, ic] = min(s.y.^2 + s.z.^2);
m.Ub    = sum(w.*s.U(:,1))/sum(w);
m.Ucl   = s.U(ic,1);
m.R11   = max(s.R(:,1));
m.k     = max(s.k);
m.Us    = max(s.Us);
m.aniso = max(abs(reshape(A(a,b),[],1)));
m.vw    = max(abs(reshape(V(a,b),[],1)));
end

function [Y, Z, R] = local_dnsgrid(D, n)
Y = reshape(D.y, n, n);  Z = reshape(D.z, n, n);
R = reshape(D.R, n, n, 6);
if abs(Y(1,1) - Y(2,1)) < 1e-12
    Y = Y.'; Z = Z.'; R = permute(R, [2 1 3]);
end
end

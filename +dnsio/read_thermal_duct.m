function D = read_thermal_duct(tag, root)
%READ_THERMAL_DUCT  Modesti & Pirozzoli (2022) thermal square-duct DNS.
%
%   D = dnsio.read_thermal_duct('A')      % Re_tau = 150, secondary flow on
%   D = dnsio.read_thermal_duct('A0')     % Re_tau = 154, secondary flow SUPPRESSED
%
%   Source: D. Modesti & S. Pirozzoli, "Direct numerical simulation of forced
%   thermal convection in square ducts up to Re_tau ~ 2000", J. Fluid Mech. 941
%   (2022) A16; arXiv:2203.07878. Files data/SDT_Re2000/DUCT_DATA/plotyz_<tag>.dat,
%   Tecplot ASCII POINT packing, 20 variables on a 128 x 128 ordered grid.
%
%   -----------------------------------------------------------------------
%   WHICH BULK TEMPERATURE THE NUSSELT NUMBER IS BUILT ON
%   -----------------------------------------------------------------------
%   The paper defines TWO cross-sectional temperatures and uses them for
%   different purposes:
%
%       theta_b = (1/A) int (Theta - theta_w) dA                 area average
%       theta_m = (1/(u_b A)) int U (Theta - theta_w) dA         mixed mean
%
%   and builds the Nusselt number on the MIXED MEAN:
%
%       St = q_w/(u_b theta_m),      Nu = St * Re_b * Pr
%          =>  Nu = D_h <dTheta/dn>_wall / theta_m .
%
%   The stored column "theta/theta_bulk" is normalised by the AREA AVERAGE,
%   not by theta_m. Verified here, not assumed: with the quadrature repaired
%   (below), int (theta/theta_bulk) dA / A = 1.0004 while the mixed-mean
%   normalisation would give 0.91 at Re_tau = 150. The two differ by 9.7% at
%   Re_tau = 150, falling to 1.2% at Re_tau = 2041.
%
%   Building the Nusselt target on the stored normalisation therefore
%   OVERSTATES Nu by 2-11% and does not reproduce the published table. This
%   function uses theta_m, and checks itself against the published values.
%
%   -----------------------------------------------------------------------
%   QUADRATURE
%   -----------------------------------------------------------------------
%   The stored points are cell centres and the outermost one does not lie on
%   the wall (y/h = 0.9963 at Re_tau = 150). A plain midpoint rule drops a
%   sliver at each wall which, on this wall-clustered grid, is as wide as the
%   first cell it keeps. The domain is [-1,1]^2, so the edge cells are extended
%   to the wall exactly - the same treatment the momentum force balance in this
%   project applies for the same reason.
%
%   The repair is measurable, because u_bulk IS the area average of u by
%   definition, so int (u/u_bulk) dA / A = 1 identically. That ratio moves from
%   1.0075 to 1.0004 at Re_tau = 150 when the edges are extended. It is
%   returned as D.quadErr so every case carries its own quadrature evidence.
%
%   -----------------------------------------------------------------------
%   KNOWN DEFECTIVE FILES - both detected by the checks above, not assumed
%   -----------------------------------------------------------------------
%     plotyz_B.dat   int(u/u_b)dA/A = 1.0218 after the quadrature repair, ten
%                    times any other case, and the Nu it implies is 15% above
%                    the published 26.9 while every other case agrees to 1.7%.
%                    Its theta_b+ (13.53) also falls below case A's (14.86)
%                    although Re_tau is higher, which no wall-bounded flow does.
%                    FIELD DATA UNUSABLE. The published Nu = 26.9 is unaffected
%                    and is still a valid target.
%     plotyz_C0.dat  the theta^* column is negative throughout and of order
%                    -1e10. UNUSABLE. Published Nu = 44.5 is unaffected.
%
%   D.defect is empty for a sound file and carries the reason otherwise.
%   Callers that plot field data must check it.

if nargin < 2 || isempty(root)
    root = fullfile('data','SDT_Re2000','DUCT_DATA');
end
fn = fullfile(root, ['plotyz_' tag '.dat']);
assert(isfile(fn), 'dnsio:missingFile', 'not found: %s', fn);

txt = fileread(fn);

% Re_tau from the TITLE line, not from a lookup table, so the file is the
% authority on which case this is. Cross-checked below against the file's own
% y+ and y/h columns.
tk = regexp(txt, 'Retau\s*=?\s*(\d+)', 'tokens', 'once');
assert(~isempty(tk), 'dnsio:noRetau', 'no Retau in the title of %s', fn);
D.Retau = str2double(tk{1});

% Count the quoted names between VARIABLES and ZONE. The TITLE line is quoted
% too, so counting quotes over the whole header returns 21 and not 20.
hdr = extractBetween(txt, 'VARIABLES', 'ZONE');
nv  = numel(regexp(hdr{1}, '"[^"]*"', 'match'));
assert(nv == 20, 'dnsio:varCount', '%s declares %d variables, expected 20', fn, nv);

szI = str2double(regexp(txt, 'I\s*=\s*(\d+)', 'tokens', 'once'));
szJ = str2double(regexp(txt, 'J\s*=\s*(\d+)', 'tokens', 'once'));

k = regexp(txt, 'DATAPACKING\s*=\s*POINT', 'end', 'once');
M = sscanf(txt(k+1:end), '%f');
n = floor(numel(M)/20);
assert(n == szI*szJ, 'dnsio:sizeMismatch', ...
       '%s: %d points read, header declares I*J = %d', fn, n, szI*szJ);
M = reshape(M(1:20*n), 20, []).';

D.file = fn;  D.tag = tag;  D.I = szI;  D.J = szJ;
D.z = M(:,1);  D.y = M(:,2);
D.u = M(:,5);  D.th = M(:,15);
D.tu = M(:,17); D.tv = M(:,18); D.tw = M(:,19);
D.uu = M(:,9); D.vv = M(:,10); D.ww = M(:,11);
D.uv = M(:,12); D.uw = M(:,13); D.vw = M(:,14);
D.M  = M;
D.Pr = 1.0;                               % stated in the paper; Pr = 1 throughout

% POINT packing with y varying fastest (the first two records of every file
% repeat z/h while y/h advances), so the first index is y.
G  = @(c) reshape(M(:,c), szI, szJ);
y  = G(2);  z = G(1);  u = G(5);  th = G(16);  r15 = G(15);

% Re_tau implied by the file's own columns: y+ = (y/h + 1)*Re_tau
mm = M(:,2) < 0;
D.RetauImplied = median(M(mm,4)./(M(mm,2)+1));

% ---- quadrature, edges extended to the wall at +-1 ----------------------
dA = local_dv(y(:,1))*local_dv(z(1,:).').';
A  = sum(dA(:));
D.quadErr = 100*(sum(sum(dA.*u))/A - 1);      % must be 0; u_b IS <u> by defn

% ---- bulk scales -------------------------------------------------------
% U_b/u_tau as a pointwise column ratio: exact, no quadrature involved.
D.Ubplus = local_ratio(M(:,6), M(:,5));
% theta_b+ (area) likewise, from the stored normalisation.
D.Tbplus = local_ratio(M(:,16), M(:,15));
% theta_m+ (mixed mean) by its definition. This is the one Nu is built on.
D.Tmplus = sum(sum(dA.*u.*th))/sum(sum(dA.*u));
D.areaCheck = sum(sum(dA.*r15))/A;            % 1 confirms column 15 is area-normalised

D.Reb    = 2*D.Ubplus.value*D.Retau;          % D_h = 2h
D.Nu     = 2*D.Retau*D.Pr/D.Tmplus;           % recomputed from the file
D.NuArea = 2*D.Retau*D.Pr/D.Tbplus.value;     % what the stored normalisation gives

% ---- the published values, and this reader checked against them ---------
% Modesti & Pirozzoli (2022) table 1. These are the citable targets; the
% recomputation above exists to verify the pipeline, not to replace them.
pub = struct('A',{{4410,150,18.1}}, 'B',{{7000,227,26.9}}, 'C',{{12000,365,41.9}}, ...
             'D',{{17800,519,57.6}}, 'E',{{40000,1055,109.0}}, 'F',{{84000,2041,197.0}}, ...
             'A0',{{4410,154,21.1}}, 'B0',{{7000,231,30.0}}, 'C0',{{12000,367,44.5}}, ...
             'D0',{{17800,515,59.6}});
if isfield(pub, tag)
    p = pub.(tag);
    D.RebPaper = p{1};  D.RetauPaper = p{2};  D.NuPaper = p{3};
    D.NuAgree  = 100*(D.Nu - D.NuPaper)/D.NuPaper;
else
    D.RebPaper = NaN; D.RetauPaper = NaN; D.NuPaper = NaN; D.NuAgree = NaN;
end

% ---- defect detection --------------------------------------------------
D.defect = '';
if abs(D.quadErr) > 0.5
    D.defect = sprintf('int(u/u_b)dA/A off by %+.2f%% after quadrature repair', D.quadErr);
end
if any(M(:,16) < 0)
    D.defect = 'theta^* column is negative throughout - corrupt';
end
if isempty(D.defect) && isfinite(D.NuAgree) && abs(D.NuAgree) > 5
    D.defect = sprintf('recomputed Nu is %+.1f%% from the published value', D.NuAgree);
end

% secondary-flow magnitude, for the suppressed-case comparison
D.Usmax = max(hypot(M(:,7), M(:,8)));         % max |(v,w)|/U_b
end

% =========================================================================
function r = local_ratio(num, den)
%LOCAL_RATIO  A constant recovered as a field-wide ratio, with its spread.
%   Cells where the denominator is near zero (the wall, where both columns
%   vanish) are excluded: there the ratio is 0/0 and carries no information.
m = den > 1e-6 & isfinite(num) & isfinite(den);
v = sort(num(m)./den(m));
r.value  = v(max(1,round(0.5*numel(v))));
lo = v(max(1,round(0.01*numel(v))));  hi = v(max(1,round(0.99*numel(v))));
r.spread = 100*(hi-lo)/r.value;               % per cent
r.n      = sum(m);
end

% -------------------------------------------------------------------------
function d = local_dv(v)
%LOCAL_DV  Cell widths from centres, with the end cells extended to the wall.
%   The duct is [-1,1]^2 by construction. Leaving the end faces at the
%   outermost CENTRE drops a wall sliver as wide as the first cell kept,
%   because the DNS grid is clustered there.
v = v(:); e = [v(1); 0.5*(v(1:end-1)+v(2:end)); v(end)];
e(1) = -1; e(end) = 1;
d = diff(e);
end

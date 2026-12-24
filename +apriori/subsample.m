function s = subsample(d, stride)
%SUBSAMPLE  Thin an a priori struct to every STRIDE-th cross-plane point.
%
%   s = apriori.subsample(d, 4)
%
%   VALID BECAUSE THE ASM IS POINTWISE. apriori.solve_asm evaluates a local
%   algebraic balance - no spatial derivatives - so dropping points changes
%   nothing about what is computed at the points that remain. The elliptic
%   blending scalar alpha IS a PDE solution, but it is solved on the FULL grid
%   inside dnsio.to_apriori_struct before this is applied, so its values are
%   unaffected too.
%
%   The correlation coefficient is a cross-section average, and a uniform
%   stride is an unbiased sample of it. Use this to explore parameter space
%   cheaply, then confirm the final numbers on the full grid - a thinned grid
%   is for navigation, not for the quoted result.

if nargin < 2 || isempty(stride), stride = 4; end
if stride <= 1, s = d; return; end

ny = d.ny;  nz = d.nz;
ii = 1:stride:ny;
jj = 1:stride:nz;
lin = reshape(1:(ny*nz), ny, nz);
idx = reshape(lin(ii, jj), [], 1);

s = d;
s.ny = numel(ii);  s.nz = numel(jj);
flds = {'R','S','Om','k','eps','alpha','alphaW','y','z','area'};
for f = flds
    if isfield(d, f{1})
        v = d.(f{1});
        s.(f{1}) = v(idx, :);
    end
end
if isfield(d,'n'), s.n = d.n(idx, :, :); end
s.stride = stride;
end

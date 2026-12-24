function res = apriori_test(dns, opts)
%APRIORI_TEST  Inject exact DNS fields into the closure and score it.
%
%   THIS IS THE STEP THE PLAN SAYS IS USUALLY MISSING. Without it you cannot
%   separate closure error from solver error, and a reviewer will say so.
%
%   INPUT dns : struct from +dnsio with fields
%                 .R      [N x 6] Reynolds stresses
%                 .eps    [N x 1]
%                 .S      [N x 6] mean strain
%                 .Om     [N x 3] mean rotation
%                 .alpha  [N x W] blending scalar per wall (or wall distance
%                                 already mapped through blocking_measure)
%                 .n      [N x 3 x W] blocking directions
%                 .phiDNS [N x 6] exact redistribution, if available
%
%   OUTPUT res.Ctil_*  correlations, res.err_* L2 errors, res.phi_* fields

if nargin < 2, opts = struct(); end
if ~isfield(opts,'model'),    opts.model    = 'SSG';  end
if ~isfield(opts,'blocking'), opts.blocking = true;   end
C = model.constants();

k = 0.5*sum(dns.R(:,1:3), 2);
switch upper(opts.model)
    case 'LRR', phiH = model.phi_LRR(dns.R, dns.eps, k, dns.S, dns.Om, C);
    case 'SSG', phiH = model.phi_SSG(dns.R, dns.eps, k, dns.S, dns.Om, C);
end

if opts.blocking
    lam    = model.blocking_measure(dns.alpha, C);
    Lambda = model.lambda_confinement(lam, C);
    phiB   = model.phi_blocking(dns.R, dns.eps, k, dns.n, lam, Lambda, C);
else
    phiB   = zeros(size(phiH));
    Lambda = zeros(size(k));
end
phi = phiH + phiB;
util.assert_traceless(phi, 1e-8, 'a priori phi');

res = struct('phiH', phiH, 'phiB', phiB, 'phi', phi, 'Lambda', Lambda);
if isfield(dns, 'phiDNS') && ~isempty(dns.phiDNS)
    res.Ctil_phi = apriori.correlation_Cij(phi,  dns.phiDNS);
    res.err_phi  = util.relerr(phi, dns.phiDNS);
    res.Ctil_base = apriori.correlation_Cij(phiH, dns.phiDNS);
    res.err_base  = util.relerr(phiH, dns.phiDNS);
    res.improvement = res.err_base - res.err_phi;   % positive = the term helps
end
end

function test_traceless()
%TEST_TRACELESS  Every redistribution term must have zero trace.
%   A redistribution model that adds energy is not a redistribution model.
rng(7);
N = 40;
[R, k] = local_randR(N);
eps = 0.5 + rand(N,1);
S   = randn(N,6);  Om = randn(N,3);

util.assert_traceless(model.phi_LRR(R,eps,k,S,Om), 1e-8, 'phi_LRR');
util.assert_traceless(model.phi_SSG(R,eps,k,S,Om), 1e-8, 'phi_SSG');

% blocking term, arbitrary non-orthogonal directions
W = 3;
n = randn(N,3,W);
for w = 1:W, n(:,:,w) = n(:,:,w)./vecnorm(n(:,:,w),2,2); end
lam = rand(N,W);
Lam = model.lambda_confinement(lam);
util.assert_traceless(model.phi_blocking(R,eps,k,n,lam,Lam), 1e-9, 'phi_blocking');
end

function [R,k] = local_randR(N)
R = zeros(N,6);
for q = 1:N
    A = randn(3); A = A*A.' + 0.05*eye(3);
    R(q,:) = util.full2voigt(A);
end
k = 0.5*sum(R(:,1:3),2);
end

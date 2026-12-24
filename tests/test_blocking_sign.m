function test_blocking_sign()
%TEST_BLOCKING_SIGN  The term must BLOCK, not REFLECT.
%
%   This is the guard against silently reintroducing Gibson-Launder physics.
%   Take isotropic turbulence next to a single wall with normal e_y. Blocking
%   must REMOVE energy from the wall-normal component (phi_22 < 0) and give it
%   to the wall-parallel components (phi_11, phi_33 > 0).
%
%   If this test ever fails, someone has flipped a sign to make the model
%   "reflect". See Manceau, Wang & Laurence (2001) and Gerolymos, Senechal &
%   Vallet (2013) for why that is wrong.

C   = model.constants();
k   = 1.0;
R   = (2/3)*k*[1 1 1 0 0 0];      % isotropic
eps = 1.0;

n   = zeros(1,3,1);  n(1,2,1) = 1;   % wall normal = +y
lam = 1;                              % at the wall
Lam = model.lambda_confinement(lam, C);

phiB = model.phi_blocking(R, eps, k, n, lam, Lam, C);

assert(phiB(2) < 0, ...
  ['phi_22,B must be NEGATIVE: blocking suppresses the wall-normal ' ...
   'fluctuation. Got %.4f. Has the sign been flipped to make this an ' ...
   'echo term?'], phiB(2));
assert(phiB(1) > 0 && phiB(3) > 0, ...
  ['phi_11,B and phi_33,B must be POSITIVE: the blocked energy goes into ' ...
   'the wall-parallel components. Got %.4f and %.4f.'], phiB(1), phiB(3));
assert(abs(sum(phiB(1:3))) < 1e-12, 'Blocking term is not traceless.');
end

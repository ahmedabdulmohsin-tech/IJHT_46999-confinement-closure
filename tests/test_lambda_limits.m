function test_lambda_limits()
%TEST_LAMBDA_LIMITS  Structural properties of the confinement parameter.
C = model.constants();

% far from every wall, Lambda must vanish
assert(model.lambda_confinement([0 0], C) == 0, 'Lambda must vanish in the free region.');

% one wall at contact gives exactly 1
assert(abs(model.lambda_confinement(1, C) - 1) < 1e-12, 'Single-wall Lambda must be 1.');

% two walls at contact must exceed one wall (that is the whole point)
L1 = model.lambda_confinement(1,     C);
L2 = model.lambda_confinement([1 1], C);
assert(L2 > L1, 'Two walls must give more blocking than one.');

% monotonicity in each argument
a = model.lambda_confinement([0.3 0.2], C);
b = model.lambda_confinement([0.6 0.2], C);
assert(b > a, 'Lambda must increase with any per-wall blocking measure.');

% blocking measure endpoints
assert(model.blocking_measure(0, C) == 1, 'lam must be 1 at the wall (alpha = 0).');
assert(model.blocking_measure(1, C) == 0, 'lam must be 0 far away (alpha = 1).');
end

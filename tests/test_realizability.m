function test_realizability()
%TEST_REALIZABILITY  Projection must repair, and must not damage, the field.
rng(3);
N = 30;
R = zeros(N,6);
for q = 1:N
    A = randn(3); A = A*A.' + 0.1*eye(3);
    R(q,:) = util.full2voigt(A);
end

% already realizable: projection is a no-op
[Rp, nFixed] = model.realizability_project(R);
assert(nFixed == 0, 'Projection altered an already realizable field.');
assert(max(abs(Rp(:)-R(:))) < 1e-12, 'Projection is not idempotent on valid input.');

% break one point and confirm it is repaired
Rbad = R;  Rbad(5,1) = -1;
[Rf, nf] = model.realizability_project(Rbad);
assert(nf >= 1, 'Projection failed to detect a non-realizable point.');
A = util.voigt2full(Rf(5,:));
assert(min(eig(0.5*(A+A.'))) >= -1e-10, 'Repaired point is still not realizable.');
end

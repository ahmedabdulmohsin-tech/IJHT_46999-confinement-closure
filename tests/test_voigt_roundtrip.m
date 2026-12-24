function test_voigt_roundtrip()
%TEST_VOIGT_ROUNDTRIP  Index bookkeeping is where silent sign errors live.
rng(11);
v = randn(25,6);
d = util.full2voigt(util.voigt2full(v)) - v;
assert(max(abs(d(:))) < 1e-14, ...
    'Voigt round-trip is lossy.');

% omega -> full must be antisymmetric with the stated component order
Om = randn(4,3);
W  = util.omega2full(Om);
for q = 1:4
    assert(norm(W(:,:,q) + W(:,:,q).') < 1e-14, 'omega2full is not antisymmetric.');
    assert(abs(W(1,2,q) - Om(q,1)) < 1e-14, 'w12 mapped to the wrong slot.');
    assert(abs(W(1,3,q) - Om(q,2)) < 1e-14, 'w13 mapped to the wrong slot.');
    assert(abs(W(2,3,q) - Om(q,3)) < 1e-14, 'w23 mapped to the wrong slot.');
end
end

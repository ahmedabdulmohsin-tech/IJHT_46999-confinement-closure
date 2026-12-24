function test_A1_derivation()
%TEST_A1_DERIVATION  The single-wall RDT blocking result must stay exact.
%
%   symderiv.derive_A1_blocking integrates the Hunt & Graham surface blocking
%   over the sphere of wavevector directions and must return A1 = 3/2 exactly,
%   for both wall-parallel components, with no property of E(k) used. If this
%   ever stops being exact, the integration has been broken - the answer is a
%   rational number, not a fit.

if isempty(ver('symbolic'))
    fprintf('  [SKIP] test_A1_derivation - Symbolic Math Toolbox not present\n');
    return
end

out = symderiv.derive_A1_blocking(false);

assert(isequal(simplify(out.A1 - sym(3)/2), sym(0)), ...
    'test_A1_derivation:A1', ...
    'Single-wall amplification came out %s, expected exactly 3/2.', char(out.A1));

assert(isequal(simplify(out.A3 - sym(3)/2), sym(0)), ...
    'test_A1_derivation:A3', ...
    'Spanwise amplification came out %s, expected exactly 3/2.', char(out.A3));

% The two pieces separately: 2/3 incident and 1/3 from the blocking correction.
assert(isequal(simplify(out.I_incident - sym(2)/3), sym(0)), ...
    'test_A1_derivation:incident', 'Incident integral is not 2/3.');
assert(isequal(simplify(out.I_blocking - sym(1)/3), sym(0)), ...
    'test_A1_derivation:blocking', 'Blocking integral is not 1/3.');

% The sqrt(2) composition relation, to the precision the published corner
% value is quoted at. This is an OBSERVATION about the two anchors, not a
% derivation of the composition rule - see model.constants.
assert(abs(out.sqrt2_ratio - sqrt(2)) < 5e-4, ...
    'test_A1_derivation:sqrt2', ...
    'A2/A1 = %.6f, expected sqrt(2) = %.6f to within 5e-4.', ...
    out.sqrt2_ratio, sqrt(2));

fprintf('  [PASS] test_A1_derivation  (A1 = 3/2 exact, A2/A1 = %.5f)\n', ...
        out.sqrt2_ratio);
end

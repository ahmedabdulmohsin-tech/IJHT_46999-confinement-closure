function test_corner_gate()
%TEST_CORNER_GATE  The RDT corner anchor must be reachable, and the default
%   constant must NOT already satisfy it.
%
%   Two assertions, both deliberate:
%     1. With the exponent implied by the two RDT anchors, the model
%        reproduces the Nagata et al. (2010) corner value 2.121.
%     2. With the shipped default p, it does NOT. The default is a placeholder
%        and this test exists to stop anyone inheriting it unexamined.

C = model.constants();

p  = symderiv.solve_p_from_anchors();
[okDerived, ~] = evalc_pass(@() symderiv.check_corner_limit(p));
assert(okDerived, 'Derived exponent fails to reproduce the 2.121 corner anchor.');

[okDefault, ~] = evalc_pass(@() symderiv.check_corner_limit(C.blocking.p));
assert(~okDefault, ...
  ['The shipped default p = %g now satisfies the corner anchor. If that is ' ...
   'intentional (WP1 is closed and the constant was updated), update this ' ...
   'test. If not, someone changed a constant without doing the derivation.'], ...
   C.blocking.p);
end

function [ok, txt] = evalc_pass(f)
txt = evalc('ok = f();');
end

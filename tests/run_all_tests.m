function ok = run_all_tests()
%RUN_ALL_TESTS  Entry point for the repository test suite.
%   From the repository root:  addpath('matlab'); tests.run_all_tests
%   or simply:                 run('tests/run_all_tests.m')
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'matlab'));

names = {'test_traceless','test_lambda_limits','test_realizability', ...
         'test_voigt_roundtrip','test_blocking_sign','test_corner_gate', ...
         'test_dnsio_readers','test_A1_derivation','test_ebrsm_reduction'};
pass = true(1, numel(names));
fprintf('\n=== confinement-rsm test suite ===\n');
for i = 1:numel(names)
    try
        feval(names{i});
        fprintf('  [PASS] %s\n', names{i});
    catch ME
        pass(i) = false;
        fprintf('  [FAIL] %s : %s\n', names{i}, ME.message);
    end
end
ok = all(pass);
fprintf('=== %d/%d passed ===\n\n', sum(pass), numel(pass));
if ~ok && nargout == 0
    error('tests:failed','%d test(s) failed.', sum(~pass));
end
end

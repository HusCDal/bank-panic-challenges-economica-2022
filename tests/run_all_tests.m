function results = run_all_tests()
% RUN_ALL_TESTS Run unit tests and (when available) golden-benchmark tests.
%
% Purpose:
%   Executes TestCoreEngine (always) and TestGoldenEquivalence (only when
%   the local gitignored _legacy/benchmark/ folder is present), printing a
%   summary table and failing loudly on any test failure.
%
% Inputs:
%   None.
%
% Outputs:
%   results - matlab.unittest.TestResult array.

testDir  = fileparts(mfilename('fullpath'));
repoRoot = fileparts(testDir);
addpath(repoRoot);

suites = {fullfile(testDir, 'TestCoreEngine.m')};
if exist(fullfile(repoRoot, '_legacy', 'benchmark'), 'dir') == 7
    suites{end + 1} = fullfile(testDir, 'TestGoldenEquivalence.m');
end

results = runtests(suites);
disp(table(results));

nFail = sum([results.Failed]);
if nFail > 0
    error('run_all_tests:TestsFailed', '%d of %d tests failed.', nFail, numel(results));
end
fprintf('All %d tests PASSED.\n', numel(results));
end

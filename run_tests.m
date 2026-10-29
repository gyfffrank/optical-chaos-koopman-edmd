function results = run_tests()
%RUN_TESTS Core MATLAB unit tests; failure throws an error for batch use.
cfg = setupProject();
results = runtests(fullfile(cfg.root,'tests'));
disp(table(results));
summary = table(results);
save(fullfile(cfg.resultsDir,'test_results.mat'),'summary');
assert(all([results.Passed]),'OpticalChaos:TestsFailed','One or more tests failed.');
end

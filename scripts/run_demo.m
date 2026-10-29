function results = run_demo(cfg)
%RUN_DEMO Reproduce all simulation figures and numerical results, no hardware.
% From CourseProject: cfg=setupProject(); results=run_demo(cfg);
if nargin < 1, cfg = setupProject(); end
rng(cfg.seed,'twister');
fprintf('PHYS 451 optical feedback simulation; seed %d\n',cfg.seed);
results.scalar = run_scalar_demo(cfg);
results.bifurcation = run_bifurcation_study(cfg);
results.edmd = run_edmd_study(cfg);
results.fourier = run_fourier_simulation(cfg);
results.virtual = run_virtual_experiment(cfg);
writeNumericalSummary(results,cfg);
save(fullfile(cfg.resultsDir,'demo_results.mat'),'results','cfg','-v7');
fprintf('Simulation complete. PNG and MAT outputs: %s\n',cfg.resultsDir);
end

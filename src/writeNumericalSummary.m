function writeNumericalSummary(results,cfg)
%WRITENUMERICALSUMMARY Export measured simulation diagnostics, not lab claims.
fid = fopen(fullfile(cfg.resultsDir,'numerical_summary.txt'),'w');
if fid < 0, error('OpticalChaos:Output','Cannot create numerical summary.'); end
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'PHYS 451 optical feedback: simulation only\nMATLAB %s; seed %d\n\n',version,cfg.seed);
fprintf(fid,'First period-doubling threshold (b=0): %.12f\n',results.scalar.threshold.g);
fprintf(fid,'Scalar trajectories: 3000 transients, 4096 samples at default settings.\n');
fprintf(fid,'gain\tLyapunov/iteration\tperiod (0 unresolved)\n');
for k=1:numel(results.scalar.gains)
    d = results.scalar.diagnostics{k};
    fprintf(fid,'%.4f\t%+.9f\t%d\n',results.scalar.gains(k),d.lyapunov,d.period);
end
fprintf(fid,'\nEDMD: independent validation trajectories, true lifted propagation.\n');
fprintf(fid,'gain\trank\tcondition\tRMSE h1\tRMSE h10\tRMSE last\tlast horizon\n');
for k=1:numel(results.edmd.regimes)
    r = results.edmd.regimes(k);
    fprintf(fid,'%.2f\t%d\t%.5g\t%.5g\t%.5g\t%.5g\t%d\n',r.gain, ...
        r.model.rank,r.model.conditionNumber,r.rmse(2),r.rmse(min(11,end)),r.rmse(end),numel(r.rmse)-1);
end
fprintf(fid,'\nFourier ROI visibility: %.9f\n',results.fourier.calibration.visibility);
fprintf(fid,'Maximum relative FFT power error: %.5g\n',max(results.fourier.powerRelativeErrors));
fprintf(fid,'Maximum calibrated optical-map error: %.5g\n', ...
    max(abs(results.fourier.opticalMap-results.fourier.idealMap)));
fprintf(fid,'Full FFT feedback one-step residual: %.5g\n',results.virtual.idealMapMaxResidual);
fprintf(fid,'Full FFT ideal LE: %.7f\n',results.virtual.idealLE);
fprintf(fid,'Full FFT read-noise conditional LE: %.7f\n',results.virtual.noisyConditionalLE);
fprintf(fid,'Observed normalized read-noise std: %.7f\n',results.virtual.observedNoiseStd);
fprintf(fid,'\nFinite-grid periodic windows and coexistence flags require targeted verification.\n');
fprintf(fid,'Noisy conditional LE is not evidence of deterministic chaos.\n');
fprintf(fid,'Chaotic finite-dictionary eigenvalues are not asserted to be isolated Koopman eigenvalues.\n');
fprintf(fid,'Illustrative optical geometry; no device calibration or laboratory data used.\n');
end

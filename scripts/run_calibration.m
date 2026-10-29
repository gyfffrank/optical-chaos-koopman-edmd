function calibration = run_calibration(cfg)
%RUN_CALIBRATION Virtual calibration only; no connected hardware required.
if nargin < 1, cfg = setupProject(); end
io = makeVirtualExperiment(cfg.optics,cfg.virtual);
calibration = runCalibration(io,cfg.optics,cfg.virtual,cfg.calibration);
save(fullfile(cfg.resultsDir,'virtual_calibration.mat'),'calibration','cfg');
fig = figure('Name','Virtual calibration','Position',[100 100 1050 400]);
tiledlayout(1,2);
nexttile; plot(calibration.theta,mean(calibration.signalRepeats,2),'o'); hold on
plot(calibration.theta,calibration.A+calibration.B*cos(calibration.theta+calibration.delta),'-');
xlabel('Relative phase \theta (rad)'); ylabel('Integrated ROI signal'); grid on
title(sprintf('Visibility %.3f; passed=%d',calibration.visibility,calibration.passed));
legend('Virtual camera','Sinusoidal fit','Location','best');
nexttile; plot(calibration.theta,calibration.residuals,'o-'); grid on
xlabel('Relative phase \theta (rad)'); ylabel('Fit residual');
saveProjectFigure(fig,cfg.resultsDir,'virtual_calibration');
fprintf('Virtual calibration: B=%.6g, visibility=%.6f, passed=%d\n', ...
    calibration.B,calibration.visibility,calibration.passed);
end

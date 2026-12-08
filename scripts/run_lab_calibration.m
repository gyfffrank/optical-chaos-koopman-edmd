function result = run_lab_calibration(cfg, bench, roiFile, opts)
%RUN_LAB_CALIBRATION Live phase scan and fringe fit only; no feedback.
%   run_lab_calibration(cfg,bench,'lab_runs/<preview run>/roi.mat')
% Same as run_lab_feedback with no gains: writes measured_calibration.mat,
% calibration.png and frames.csv into a new run folder.
if nargin < 4, opts = struct(); end
if ~isfield(opts,'kind'), opts.kind = 'calibration'; end
result = run_lab_feedback(cfg,bench,roiFile,[],opts);
end

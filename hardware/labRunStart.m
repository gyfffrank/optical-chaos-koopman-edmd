function run = labRunStart(cfg, opts, kind)
%LABRUNSTART Common start of a live lab script: opt-in check, run folder, PC guard.
% opts.runDir   folder for this run (default lab_runs/<UTC time>_<kind>)
% opts.backend  injected backend for offline tests; the PC guard is skipped then
if ~isfield(cfg,'hardware') || ~isequal(cfg.hardware.enableLive,true)
    error('OpticalChaos:LiveDisabled', ...
        'Live acquisition is off. Set cfg.hardware.enableLive=true for a lab run; see docs/LAB_RUNBOOK.md.');
end
run.backend = [];
if isfield(opts,'backend'), run.backend = opts.backend; end
if isfield(opts,'runDir') && ~isempty(opts.runDir)
    run.dir = opts.runDir;
else
    stamp = char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss'));
    run.dir = fullfile(cfg.root,'lab_runs',[stamp '_' kind]);
end
if ~isfolder(run.dir), mkdir(run.dir); end
if isempty(run.backend)
    run.guard = labGuard('start');
else
    run.guard = onCleanup(@() []);
end
fprintf('LAB451 %s start %s UTC, run folder %s\n',kind, ...
    char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss')),run.dir);
end

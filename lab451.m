function varargout = lab451(step, varargin)
%LAB451 Entry point for the live lab steps, written for one-line matlab -batch calls.
% Run from the project root on the lab PC, with the environment variable
% PHYS410_ROOT set to the PHYS-410 repository root:
%   matlab -batch "lab451 check"                         dependencies; no hardware
%   matlab -batch "lab451 tests"                         the unit tests; no hardware
%   matlab -batch "lab451 preview 300 p1"                4 frames at 300 us -> lab_runs/p1
%   matlab -batch "lab451 settle p1 s1"                  SLM settling time -> lab_runs/s1
%   matlab -batch "lab451 calibration p1 s1 c1"          phase scan only -> lab_runs/c1
%   matlab -batch "lab451 feedback p1 s1 f1 0.5 1 1.4"   scan + loops -> lab_runs/f1
%   matlab -batch "lab451 sweep p1 s1 w1 1.0 2.8 61 150" 61 gains, 150 steps each -> lab_runs/w1
%   matlab -batch "lab451 replicas p1 s1 r1 8 10 10 0.5 1.4 2.5"  8 starts x 10 repeats, 10 steps
%   matlab -batch "lab451 seeds p1 s1 e1 24 40 1.0 2.0"  24 different starts, 40 steps
% preview, settle, calibration, feedback, sweep, replicas and seeds drive the SLM and the camera: calling
% them is the explicit opt-in (the configuration default stays enableLive=false).
% They refuse a run name whose folder already holds files, so no acquisition is
% overwritten. Each prints "LAB451 <step> ok ..." on success.
cfg = setupProject();
bench = labBenchConfig();
runs = fullfile(cfg.root,'lab_runs');
out = [];
switch lower(step)
    case 'check'
        out = check_lab_dependencies(bench);
    case 'tests'
        out = run_tests();
        fprintf('LAB451 tests ok: %d passed\n',nnz([out.Passed]));
    case 'preview'
        need(varargin,2,'lab451 preview <exposure_us> <name>');
        bench.exposure_us = number(varargin{1});
        cfg.hardware.enableLive = true;
        out = run_lab_preview(cfg,bench,struct('runDir',newRun(runs,varargin{2})));
    case 'settle'
        need(varargin,2,'lab451 settle <preview name> <name>');
        cfg.hardware.enableLive = true;
        out = run_lab_settle(cfg,bench,roiOf(runs,varargin{1}),struct('runDir',newRun(runs,varargin{2})));
    case {'calibration','feedback'}
        need(varargin,3,['lab451 ' lower(step) ' <preview name> <settle name> <name> [gains]']);
        gains = cellfun(@number,varargin(4:end));
        if strcmpi(step,'feedback') && isempty(gains)
            error('OpticalChaos:Lab451','lab451 feedback needs at least one gain.');
        end
        if strcmpi(step,'calibration'), gains = []; end
        settleFile = fullfile(runs,varargin{2},'settle.mat');
        if ~isfile(settleFile), error('OpticalChaos:Lab451','%s not found.',settleFile); end
        cfg.hardware.enableLive = true;
        opts = struct('runDir',newRun(runs,varargin{3}),'settleFile',settleFile, ...
            'kind',lower(step),'rawStride',100);
        out = run_lab_feedback(cfg,bench,roiOf(runs,varargin{1}),gains,opts);
    case 'sweep'
        need(varargin,6,'lab451 sweep <preview name> <settle name> <name> <first gain> <last gain> <gains> [steps]');
        count = whole(varargin{6},2);
        steps = 150; if numel(varargin) > 6, steps = whole(varargin{7},2); end
        plan = labTrajectoryPlan('sweep',linspace(number(varargin{4}),number(varargin{5}),count),steps);
        out = trajectories(cfg,bench,runs,varargin(1:3),plan,'sweep');
    case 'replicas'
        need(varargin,7,'lab451 replicas <preview name> <settle name> <name> <starts> <repeats> <steps> <gains>');
        plan = labTrajectoryPlan('replicas',cellfun(@number,varargin(7:end)), ...
            whole(varargin{6},2),whole(varargin{5},2),whole(varargin{4},1));
        out = trajectories(cfg,bench,runs,varargin(1:3),plan,'replicas');
    case 'seeds'
        need(varargin,6,'lab451 seeds <preview name> <settle name> <name> <starts> <steps> <gains>');
        plan = labTrajectoryPlan('seeds',cellfun(@number,varargin(6:end)), ...
            whole(varargin{5},2),whole(varargin{4},1));
        out = trajectories(cfg,bench,runs,varargin(1:3),plan,'seeds');
    otherwise
        error('OpticalChaos:Lab451','Unknown step "%s". See help lab451.',step);
end
if nargout, varargout{1} = out; end
end

function need(args,count,usage)
if numel(args) < count, error('OpticalChaos:Lab451','Usage: %s',usage); end
end

function value = number(text)
value = text; if ischar(text) || isstring(text), value = str2double(text); end
if ~isscalar(value) || ~isfinite(value)
    error('OpticalChaos:Lab451','"%s" is not a number.',char(string(text)));
end
end

function value = whole(text,least)
value = number(text);
if value ~= round(value) || value < least
    error('OpticalChaos:Lab451','"%s" must be a whole number of at least %d.',char(string(text)),least);
end
end

function out = trajectories(cfg,bench,runs,names,plan,kind)
roiFile = roiOf(runs,names{1});
settleFile = fullfile(runs,names{2},'settle.mat');
if ~isfile(settleFile), error('OpticalChaos:Lab451','%s not found.',settleFile); end
cfg.hardware.enableLive = true;
opts = struct('runDir',newRun(runs,names{3}),'settleFile',settleFile,'kind',kind);
out = run_lab_trajectories(cfg,bench,roiFile,plan,opts);
end

function file = roiOf(runs,name)
file = fullfile(runs,name,'roi.mat');
if ~isfile(file), error('OpticalChaos:Lab451','%s not found; run lab451 preview first.',file); end
end

function folder = newRun(runs,name)
if isempty(regexp(name,'^[A-Za-z0-9_-]+$','once'))
    error('OpticalChaos:Lab451','Run name "%s" may hold only letters, digits, - and _.',name);
end
folder = fullfile(runs,name);
if isfolder(folder) && numel(dir(folder)) > 2
    error('OpticalChaos:RunExists','%s already holds files; choose a new run name.',folder);
end
end

function report = check_lab_dependencies(bench)
%CHECK_LAB_DEPENDENCIES Check, without touching the SLM or the camera, that the
% PHYS-410 functions the live adapters call are present and look as expected.
%   check_lab_dependencies()          uses labBenchConfig (PHYS410_ROOT)
% Needs PHYS-410 at or after commit e8b7339 (2026-10-06), where camera.capture
% returns the raw Bayer buffer and slm_config takes the wavelength.
if nargin < 1 || isempty(bench), bench = labBenchConfig(); end
setupProject();
report.matlab = version; report.release = version('-release'); report.computer = computer;
fprintf('MATLAB %s on %s\n',report.matlab,report.computer);
root = bench.phys410Root;
if isempty(root) || ~isfolder(root)
    error('OpticalChaos:BenchConfig','PHYS-410 folder not found: "%s". Set PHYS410_ROOT or bench.phys410Root.',root);
end
listing = dir(root); root = listing(1).folder; % absolute, without '..'
addpath(root);
functions = {'optics.display','optics.close','camera.init','camera.capture','camera.close', ...
    'slm_config','thorlab_hardware_config','optics.modMaxGray'};
for k = 1:numel(functions)
    location = which(functions{k});
    if isempty(location) || ~startsWith(location,root)
        error('OpticalChaos:BenchConfig','%s not found under %s (found: "%s").',functions{k},root,location);
    end
end
if nargout('camera.capture') < 2
    error('OpticalChaos:BenchConfig','camera.capture has no raw output; PHYS-410 must be at or after commit e8b7339.');
end
if nargin('slm_config') < 2
    error('OpticalChaos:BenchConfig','slm_config takes no wavelength; PHYS-410 must be at or after commit e8b7339.');
end
slm = slm_config(bench.slmDevice,bench.wavelength);
needed = {'slmScreen','slmResH','slmResV','slmPixelSize','lambda','modMaxGray','invertPhase','grating'};
missing = needed(~isfield(slm,needed));
if ~isempty(missing)
    error('OpticalChaos:BenchConfig','slm_config lacks: %s.',strjoin(missing,', '));
end
hw = thorlab_hardware_config();
report.slm = slm; report.hardware = hw;
report.cameraDlls = isfile(fullfile(hw.camera.dllPath,'Thorlabs.TSI.TLCamera.dll'));
fprintf('SLM %s: %d x %d px of %g um on display %d; 2*pi = gray %d at %g nm; grating %.1f x %.1f cycles.\n', ...
    slm.name,slm.slmResH,slm.slmResV,slm.slmPixelSize*1e6,slm.slmScreen,slm.modMaxGray, ...
    slm.lambda*1e9,slm.grating.nx,slm.grating.ny);
fprintf('Camera DLLs present: %d (%s)\n',report.cameraDlls,hw.camera.dllPath);
report.screens = [];
try
    report.screens = optics.listScreens(false);
    for k = 1:numel(report.screens)
        fprintf('Display %d: %d x %d\n',report.screens(k).index,report.screens(k).width,report.screens(k).height);
    end
    if numel(report.screens) < slm.slmScreen || report.screens(slm.slmScreen).width ~= slm.slmResH || ...
            report.screens(slm.slmScreen).height ~= slm.slmResV
        fprintf('LAB451 check WARNING: display %d is not %d x %d.\n',slm.slmScreen,slm.slmResH,slm.slmResV);
    end
catch err
    firstLine = regexp(err.message,'[^\r\n]+','match','once');
    fprintf('Displays could not be listed: %s\n',firstLine);
end
report.locked = labGuard('locked');
if ispc
    [~,tasks] = system('tasklist /NH');
    report.thorCamOpen = contains(tasks,'ThorCam','IgnoreCase',true);
    report.matlabProcesses = numel(strfind(lower(tasks),'matlab.exe'));
    fprintf('PC locked: %d; ThorCam open: %d; MATLAB processes: %d\n', ...
        report.locked,report.thorCamOpen,report.matlabProcesses);
end
fprintf('LAB451 check ok\n');
end

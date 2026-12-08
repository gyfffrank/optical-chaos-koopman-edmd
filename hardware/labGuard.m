function out = labGuard(action)
%LABGUARD Keep the lab PC usable for a hardware run (Windows only).
%   cleanup = labGuard('start') refuses to start while the PC is locked (the SLM
%   then shows the lock screen), wakes the displays and holds them on until
%   MATLAB exits, and nudges the mouse every 4 minutes so the PC does not lock
%   (it locks after about 30 minutes without input). Keep the returned object
%   alive for the whole run.
%   tf = labGuard('locked') is true while the lock screen is up.
% Same method as lab/labrun.m of the PHYS-410 repository, which is proven on
% this PC. On other systems both calls do nothing.
switch action
    case 'locked'
        out = ispc && screenLocked();
    case 'start'
        if ~ispc, out = onCleanup(@() []); return; end
        if screenLocked()
            error('OpticalChaos:Locked',['The PC is locked (LogonUI.exe is running), so the SLM shows ' ...
                'the lock screen. It must be unlocked through the remote desktop first.']);
        end
        holdDisplays(); keepAwake(); pause(3);
        awake = timer('ExecutionMode','fixedSpacing','Period',240,'StartDelay',240, ...
            'TimerFcn',@(~,~) keepAwake());
        start(awake);
        out = onCleanup(@() stopTimer(awake));
    otherwise
        error('OpticalChaos:LabGuard','Unknown action %s.',action);
end
end

function tf = screenLocked()
[~,text] = system('tasklist /FI "IMAGENAME eq LogonUI.exe" /NH');
tf = contains(text,'LogonUI.exe','IgnoreCase',true);
end

function stopTimer(t)
try stop(t); delete(t); catch, end
end

function holdDisplays()
% A hidden PowerShell posts SC_MONITORPOWER on and holds
% ES_CONTINUOUS | ES_SYSTEM_REQUIRED | ES_DISPLAY_REQUIRED until this MATLAB exits.
ps = sprintf(['Add-Type -Name P -Namespace W -MemberDefinition ''' ...
    '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f); ' ...
    '[DllImport("user32.dll")] public static extern bool PostMessage(IntPtr h, uint m, IntPtr w, IntPtr l);''; ' ...
    '[void][W.P]::PostMessage([IntPtr]0xffff, 0x0112, [IntPtr]0xf170, [IntPtr](-1)); ' ...
    '[void][W.P]::SetThreadExecutionState([uint32]2147483651); Wait-Process -Id %d'],feature('getpid'));
cmd = matlab.net.base64encode(unicode2native(ps,'UTF-16LE'));
[status,text] = system(['start "" /b powershell -NoProfile -NonInteractive -WindowStyle Hidden -EncodedCommand ' cmd]);
if status ~= 0, fprintf('labGuard warning: could not hold the displays on: %s\n',strtrim(text)); end
end

function keepAwake()
% Injected input resets the Windows idle timer.
try
    robot = java.awt.Robot; p = java.awt.MouseInfo.getPointerInfo().getLocation();
    robot.mouseMove(p.x+1,p.y); robot.mouseMove(p.x,p.y);
catch
end
end

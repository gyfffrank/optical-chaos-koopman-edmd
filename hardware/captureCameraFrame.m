function [frame, info] = captureCameraFrame(captureCallback)
%CAPTURECAMERAFRAME Insert an adapter around existing MATLAB acquisition code.
% callback must return a double 2-D frame and info with monotonically
% increasing frameId, timestamp (UTC POSIX seconds), stale, saturated.
% Use actual camera frame IDs/timestamps, not host call counts as freshness.
if nargin < 1 || ~isa(captureCallback,'function_handle')
    error('OpticalChaos:MissingAdapter','Supply your existing camera acquisition callback.');
end
[frame,info] = captureCallback();
end

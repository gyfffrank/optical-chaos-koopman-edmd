function plan = labTrajectoryPlan(kind, gains, iterations, count, nStarts)
%LABTRAJECTORYPLAN Plans for run_lab_trajectories.
%   plan = labTrajectoryPlan('sweep',gains,iterations)
%       one trajectory per gain, all from the start phase q0
%   plan = labTrajectoryPlan('replicas',gains,iterations,count,nStarts)
%       count repeats of each of nStarts starts at every gain. One start is the
%       phase q0; several are x0 evenly spaced in [-0.8,0.8], shown as acos(x0).
%       The spread between repeats of one start shows how fast nearby states
%       part; several starts average the stretching over the interval.
%   plan = labTrajectoryPlan('seeds',gains,iterations,count)
%       count different starts at each gain: x0 evenly spaced in [-0.97,0.97],
%       shown as the phase acos(x0), so the first measured x is close to x0
% q0 is 1.2 rad (x0 = cos(1.2) = 0.36).
if nargin < 4 || isempty(count), count = 1; end
if nargin < 5 || isempty(nStarts), nStarts = 1; end
q0 = 1.2;
validateattributes(gains,{'numeric'},{'vector','real','finite','nonempty'});
validateattributes(iterations,{'numeric'},{'scalar','integer','>=',2});
validateattributes(count,{'numeric'},{'scalar','integer','positive'});
validateattributes(nStarts,{'numeric'},{'scalar','integer','positive'});
switch lower(kind)
    case 'sweep'
        starts = q0; repeats = 1;
    case 'replicas'
        starts = q0; repeats = count;
        if nStarts > 1, starts = acos(linspace(-0.8,0.8,nStarts)); end
    case 'seeds'
        starts = acos(linspace(-0.97,0.97,count)); repeats = 1;
    otherwise
        error('OpticalChaos:TrajectoryPlan','Unknown plan "%s": sweep, replicas or seeds.',kind);
end
plan = struct('g',num2cell(gains(:).'),'starts',starts,'repeats',repeats,'iterations',iterations);
end

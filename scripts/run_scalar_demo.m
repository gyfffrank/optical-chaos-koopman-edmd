function result = run_scalar_demo(cfg)
%RUN_SCALAR_DEMO Ideal cosine-map trajectories, cobwebs, and sensitivity.
if nargin < 1, cfg = setupProject(); end
s = struct('x0',0.123,'b',0,'representativeGains',[0.5 1 1.4 1.9 2 2.5 2.6], ...
    'transient',3000,'samples',4096);
if isfield(cfg,'scalar'), s = mergeSettings(s,cfg.scalar); end
gains = s.representativeGains;
trajectories = zeros(s.samples,numel(gains));
diagnostics = cell(1,numel(gains));
threshold = findBifurcation();
fprintf('\nIdeal scalar map, b = %.4g; b=0 first-flip reference g = %.10f\n',s.b,threshold.g);
for j = 1:numel(gains)
    trajectories(:,j) = simulateCosineMap(s.x0,gains(j),s.b,s.transient,s.samples);
    diagnostics{j} = diagnoseOrbit(trajectories(:,j),gains(j),s.b);
    fprintf('g=%5.2f  Lyapunov=% .7f  %s\n',gains(j), ...
        diagnostics{j}.lyapunov,diagnostics{j}.label);
end

gridx = linspace(-1,1,1201);
fig = figure('Visible','off','Position',[100 100 1050 680]);
hold on;
for j = 1:numel(gains)
    plot(gridx,iterateCosineMap(gridx,gains(j),s.b),'LineWidth',1.4, ...
        'DisplayName',sprintf('g = %.2g',gains(j)));
end
plot(gridx,gridx,'k--','DisplayName','identity');
xlabel('x_n'); ylabel('x_{n+1}'); title(sprintf('Ideal feedback maps, b = %.3g',s.b));
legend('Location','eastoutside'); grid on; axis([-1 1 -1 1]);
saveProjectFigure(fig,cfg.resultsDir,'01_cosine_maps'); close(fig);

fig = figure('Visible','off','Position',[100 100 1440 470]);
tiledlayout(1,3,'TileSpacing','compact');
cobwebGains = [0.5 1.4 2.0];
for j = 1:numel(cobwebGains)
    nexttile; hold on;
    g = cobwebGains(j);
    plot(gridx,iterateCosineMap(gridx,g,s.b),'k','LineWidth',1.3);
    plot(gridx,gridx,'k:');
    orbit = simulateCosineMap(s.x0,g,s.b,0,51);
    points = zeros(2,3*(numel(orbit)-1));
    for n = 1:numel(orbit)-1
        points(:,3*n-2:3*n) = [orbit(n) orbit(n) orbit(n+1); ...
            orbit(n) orbit(n+1) orbit(n+1)];
    end
    plot(points(1,:),points(2,:),'-','Color',[0.12 0.43 0.8],'LineWidth',0.8);
    xlabel('x_n'); ylabel('x_{n+1}'); title(sprintf('Cobweb: g = %.2g',g));
    axis([-1 1 -1 1]); axis square; grid on;
end
saveProjectFigure(fig,cfg.resultsDir,'02_cobwebs'); close(fig);

fig = figure('Visible','off','Position',[100 100 1200 740]);
tiledlayout(2,4,'TileSpacing','compact');
for j = 1:numel(gains)
    nexttile;
    plot(gridx,iterateCosineMap(gridx,gains(j),s.b),'Color',[0.7 0.7 0.7]); hold on;
    plot(trajectories(1:end-1,j),trajectories(2:end,j),'.','MarkerSize',7);
    title(sprintf('g = %.2g; period = %d',gains(j),diagnostics{j}.period));
    xlabel('x_n'); ylabel('x_{n+1}'); axis([-1 1 -1 1]); grid on;
end
nexttile; axis off;
text(0,0.85,{'Post-transient return maps','period = 0: unresolved by period test', ...
    'Positive Lyapunov exponent is numerical','evidence of chaos, not a proof.'}, ...
    'Units','normalized','FontSize',11);
saveProjectFigure(fig,cfg.resultsDir,'03_return_maps'); close(fig);

sensitivityGains = [0.5 1.4 2.0];
nearbyDelta = 1e-10;
sensitivity = zeros(101,numel(sensitivityGains));
fig = figure('Visible','off','Position',[100 100 1050 620]); hold on;
for j = 1:numel(sensitivityGains)
    first = simulateCosineMap(s.x0,sensitivityGains(j),s.b,0,101);
    second = simulateCosineMap(s.x0+nearbyDelta,sensitivityGains(j),s.b,0,101);
    sensitivity(:,j) = abs(first-second);
    semilogy(0:100,max(sensitivity(:,j),eps),'LineWidth',1.4, ...
        'DisplayName',sprintf('g = %.2g',sensitivityGains(j)));
end
set(gca,'YScale','log');
xlabel('Feedback iteration n'); ylabel('|x_n - x_n^{perturbed}| (display floor: eps)');
title(sprintf('Nearby initial conditions: x_0 = %.3f, perturbation = 10^{-10}',s.x0));
legend('Location','southeast'); grid on;
saveProjectFigure(fig,cfg.resultsDir,'04_initial_condition_sensitivity'); close(fig);

result = struct('settings',s,'gains',gains,'trajectories',trajectories, ...
    'diagnostics',{diagnostics},'threshold',threshold, ...
    'sensitivityGains',sensitivityGains,'sensitivity',sensitivity, ...
    'nearbyInitialPerturbation',nearbyDelta);
save(fullfile(cfg.resultsDir,'scalar_demo.mat'),'result');
end

function settings = mergeSettings(settings,overrides)
names = fieldnames(settings);
for i = 1:numel(names)
    if isfield(overrides,names{i}), settings.(names{i}) = overrides.(names{i}); end
end
end

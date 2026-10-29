function cfg = setupProject()
%SETUPPROJECT Add this project's functions and return reproducible defaults.
root = fileparts(mfilename('fullpath'));
addpath(root, fullfile(root,'config'), fullfile(root,'src'), ...
    fullfile(root,'scripts'), fullfile(root,'hardware'));
cfg = default_config();
cfg.root = root;
cfg.resultsDir = fullfile(root,'results');
if ~isfolder(cfg.resultsDir), mkdir(cfg.resultsDir); end
end

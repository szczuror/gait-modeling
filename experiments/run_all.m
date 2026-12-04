function run_all()
% Reproduce all figures and tables of the report (E1-E6).
% Cached fits (results/cache) and the data extract (data/processed) are reused if present;
% delete them for a full recomputation. e6_animation is interactive and saves nothing, so it is skipped.

addpath(fileparts(fileparts(mfilename('fullpath'))));
setup_paths;
scripts = {'e1_model', 'e2_synthetic_check', 'e3_noise', 'e4_single_cycle', ...
    'e5_data_prep', 'e6_real_fit'};
tAll = tic;
for i = 1:numel(scripts)
    run_one(scripts{i});
end
fprintf('run_all: done in %.0f s\n', toc(tAll));
end

function run_one(name)
% Separate workspace for each script.
fprintf('\n=== %s ===\n', name);
t0 = tic;
run(name);
close all;
fprintf('=== %s: %.0f s ===\n', name, toc(t0));
end

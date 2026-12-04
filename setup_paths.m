function setup_paths()
% Add project folders to the MATLAB path.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'src'), ...
    fullfile(root, 'helpers'), ...
    fullfile(root, 'experiments'));
end

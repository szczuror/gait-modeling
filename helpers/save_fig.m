function save_fig(fig, name)
% Save to results/figures as vector PDF (report) and PNG (preview).

outDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'figures');
if ~isfolder(outDir), mkdir(outDir); end
theme(fig, 'light');   % MATLAB may default to the dark theme
exportgraphics(fig, fullfile(outDir, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(outDir, [name '.png']), 'Resolution', 200);
end

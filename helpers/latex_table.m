function latex_table(name, header, rows, align)
% Write a booktabs tabular to results/tables/<name>.tex.
% header is a 1 x K cellstr and rows an N x K cellstr of ready LaTeX cells.

if nargin < 4, align = repmat('c', 1, numel(header)); end
outDir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results', 'tables');
if ~isfolder(outDir), mkdir(outDir); end

lines = {sprintf('\\begin{tabular}{%s}', align), '\toprule', ...
    [strjoin(header, ' & ') ' \\'], '\midrule'};
for i = 1:size(rows, 1)
    lines{end+1} = [strjoin(rows(i, :), ' & ') ' \\']; %#ok<AGROW>
end
lines = [lines, {'\bottomrule', '\end{tabular}'}];

fid = fopen(fullfile(outDir, [name '.tex']), 'w', 'n', 'UTF-8');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function latexLines = writeLatexTable(filepath, rowLabels, colLabels, data, numFmt, colAlign)
% WRITELATEXTABLE Write a numeric matrix with row/column labels as a LaTeX tabular.
%
% Purpose:
%   Generates clean, publication-ready LaTeX tabular files matching the
%   layout of Tables 1-4 in Christiano, Dalgic, and Li (2022), avoiding
%   the doubled alignment-string quirk of the legacy latexTable helper.
%
% Inputs:
%   filepath  - Output .tex file path (empty to skip disk write).
%   rowLabels - Cell array of N row label strings (LaTeX allowed).
%   colLabels - Cell array of M column header strings.
%   data      - N-by-M numeric matrix.
%   numFmt    - Optional printf format string (default '%.4f').
%   colAlign  - Optional tabular column alignment spec (default ['c' repmat('c',1,M)]).
%
% Outputs:
%   latexLines - Cell array of LaTeX source lines written to filepath.

[nRows, nCols] = size(data);
if nargin < 5 || isempty(numFmt)
    numFmt = '%.4f';
end
if nargin < 6 || isempty(colAlign)
    colAlign = repmat('c', 1, nCols + 1);
end

latexLines = cell(nRows + 7, 1);
idx = 1;
latexLines{idx} = sprintf('\\begin{tabular}{%s}', colAlign); idx = idx + 1;

headerCells = [{''}, reshape(colLabels, 1, [])];
latexLines{idx} = [strjoin(headerCells, ' & '), ' \\']; idx = idx + 1;
latexLines{idx} = '\hline'; idx = idx + 1;
latexLines{idx} = '\hline'; idx = idx + 1;

for r = 1:nRows
    cells = cell(1, nCols + 1);
    cells{1} = rowLabels{r};
    for c = 1:nCols
        if isnan(data(r, c))
            cells{c + 1} = 'NaN';
        else
            cells{c + 1} = sprintf(numFmt, data(r, c));
        end
    end
    latexLines{idx} = [strjoin(cells, ' & '), ' \\'];
    idx = idx + 1;
end

latexLines{idx} = '\hline'; idx = idx + 1;
latexLines{idx} = '\hline'; idx = idx + 1;
latexLines{idx} = '\end{tabular}';

if ~isempty(filepath)
    outDir = fileparts(filepath);
    if ~isempty(outDir) && ~exist(outDir, 'dir')
        mkdir(outDir);
    end
    fid = fopen(filepath, 'w');
    assert(fid > 0, 'writeLatexTable:IOError', 'Could not open %s for writing.', filepath);
    cleaner = onCleanup(@() fclose(fid));
    for k = 1:numel(latexLines)
        fprintf(fid, '%s\n', latexLines{k});
    end
end
end

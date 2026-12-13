function savePdf(figHandle, filepath, widthIn, heightIn)
% SAVEPDF Export a MATLAB figure handle to a cropped vector PDF file.
%
% Purpose:
%   Unifies the three incompatible legacy save_pdf implementations across
%   the GK, GK_dynamic, and HE sub-models by accepting explicit paper width
%   and height in inches and creating parent directories automatically.
%
% Inputs:
%   figHandle - MATLAB Figure handle.
%   filepath  - Destination PDF file path (char or string).
%   widthIn   - Paper width in inches (positive scalar).
%   heightIn  - Paper height in inches (positive scalar).
%
% Outputs:
%   Writes the vector PDF file to filepath.

outDir = fileparts(filepath);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

set(figHandle, 'PaperUnits', 'inches');
set(figHandle, 'PaperPosition', [0, 0, widthIn, heightIn]);
set(figHandle, 'PaperSize', [widthIn, heightIn]);
print(figHandle, filepath, '-dpdf');
end

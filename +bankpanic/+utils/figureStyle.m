function cmap = figureStyle()
% FIGURESTYLE Apply publication-quality MATLAB default figure styling.
%
% Purpose:
%   Configures MATLAB root graphics defaults (LaTeX text interpreter,
%   clean line widths, box borders, and Kenneth Moreland's diverging color
%   map) without clearing existing figures or polluting the caller workspace.
%
% Inputs:
%   None.
%
% Outputs:
%   cmap - 5x3 RGB color matrix from the diverging colormap.

s = [0; 0.2; 0.4; 0.7; 1];
cmap = divergingMap(s);

set(0, 'DefaultAxesColorOrder', cmap);
set(0, 'DefaultAxesLineStyleOrder', {'-', '--', ':', '-.'});
set(0, 'DefaultAxesFontName', 'Helvetica');
set(0, 'DefaultAxesFontSize', 8);
set(0, 'DefaultAxesFontWeight', 'normal');
set(0, 'DefaultAxesTickDir', 'in');
set(0, 'DefaultAxesTickLength', [0.015 0.025]);
set(0, 'DefaultAxesBox', 'on');
set(0, 'DefaultAxesLineWidth', 0.5);

set(0, 'DefaultTextFontName', 'Helvetica');
set(0, 'DefaultTextFontSize', 8);
set(0, 'DefaultTextFontWeight', 'normal');
set(0, 'DefaultTextInterpreter', 'LaTex');
set(0, 'DefaultLegendInterpreter', 'LaTex');
set(0, 'DefaultAxesTickLabelInterpreter', 'none');

set(0, 'DefaultLineLineWidth', 0.75);
set(0, 'DefaultLineMarkerSize', 6);
set(0, 'DefaultFigureColor', 'w');
end

function map = divergingMap(s)
% Perceptual diverging blue-white-red colormap (Moreland 2009 / Andy Stein).
rgb1 = [59, 76, 192] / 255;
rgb2 = [180, 4, 38] / 255;
map = zeros(numel(s), 3);
for i = 1:numel(s)
    map(i, :) = divergingMap1val(s(i), rgb1, rgb2);
end
end

function result = divergingMap1val(s, rgb1, rgb2)
msh1 = rgbToMsh(rgb1);
msh2 = rgbToMsh(rgb2);

if msh1(2) > 0.05 && msh2(2) > 0.05 && abs(msh1(3) - msh2(3)) > pi / 3
    mMid = max([msh1(1), msh2(1), 88]);
    if s < 0.5
        msh2 = [mMid, 0, 0];
        s = 2 * s;
    else
        msh1 = [mMid, 0, 0];
        s = 2 * s - 1;
    end
end

if msh1(2) < 0.05 && msh2(2) > 0.05
    msh1(3) = adjustHue(msh2, msh1(1));
elseif msh2(2) < 0.05 && msh1(2) > 0.05
    msh2(3) = adjustHue(msh1, msh2(1));
end

mshMid = (1 - s) * msh1 + s * msh2;
result = mshToRgb(mshMid);
end

function msh = rgbToMsh(rgb)
lab = xyzToLab(rgbToXyz(rgb));
m = norm(lab);
s = acos(lab(1) / m);
h = atan2(lab(3), lab(2));
msh = [m, s, h];
end

function rgb = mshToRgb(msh)
lab = [msh(1) * cos(msh(2)), ...
       msh(1) * sin(msh(2)) * cos(msh(3)), ...
       msh(1) * sin(msh(2)) * sin(msh(3))];
rgb = xyzToRgb(labToXyz(lab));
end

function h = adjustHue(mshSat, mUnsat)
if mshSat(1) >= mUnsat
    h = mshSat(3);
else
    hSpin = mshSat(2) * sqrt(mUnsat^2 - mshSat(1)^2) / (mshSat(1) * sin(mshSat(2)));
    if mshSat(3) > -pi / 3
        h = mshSat(3) + hSpin;
    else
        h = mshSat(3) - hSpin;
    end
end
end

function xyz = rgbToXyz(rgb)
r = linChannel(rgb(1)); g = linChannel(rgb(2)); b = linChannel(rgb(3));
xyz = [r * 0.4124 + g * 0.3576 + b * 0.1805, ...
       r * 0.2126 + g * 0.7152 + b * 0.0722, ...
       r * 0.0193 + g * 0.1192 + b * 0.9505] * 100;
end

function v = linChannel(c)
if c > 0.04045
    v = ((c + 0.055) / 1.055) ^ 2.4;
else
    v = c / 12.92;
end
end

function rgb = xyzToRgb(xyz)
x = xyz(1) / 100; y = xyz(2) / 100; z = xyz(3) / 100;
c = [x *  3.2406 + y * -1.5372 + z * -0.4986, ...
     x * -0.9689 + y *  1.8758 + z *  0.0415, ...
     x *  0.0557 + y * -0.2040 + z *  1.0570];
rgb = zeros(1, 3);
for i = 1:3
    if c(i) > 0.0031308
        rgb(i) = 1.055 * (c(i) ^ (1 / 2.4)) - 0.055;
    else
        rgb(i) = 12.92 * c(i);
    end
end
rgb = max(0, min(1, rgb));
end

function lab = xyzToLab(xyz)
ref = [95.047, 100.000, 108.883];
f = zeros(1, 3);
for i = 1:3
    t = xyz(i) / ref(i);
    if t > 0.008856
        f(i) = t ^ (1 / 3);
    else
        f(i) = 7.787 * t + 16 / 116;
    end
end
lab = [116 * f(2) - 16, 500 * (f(1) - f(2)), 200 * (f(2) - f(3))];
end

function xyz = labToXyz(lab)
fy = (lab(1) + 16) / 116;
fx = lab(2) / 500 + fy;
fz = fy - lab(3) / 200;
f = [fx, fy, fz];
ref = [95.047, 100.000, 108.883];
xyz = zeros(1, 3);
for i = 1:3
    if f(i)^3 > 0.008856
        xyz(i) = f(i)^3 * ref(i);
    else
        xyz(i) = ((f(i) - 16 / 116) / 7.787) * ref(i);
    end
end
end

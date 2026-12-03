function PaperFigureStyle(f, HeightCm)
%PAPERFIGURESTYLE  Size a figure for the PFC paper and set its fonts so
%   that axis labels print at the caption size.
%
%   PAPERFIGURESTYLE(F, HEIGHTCM) makes figure F 13.5 cm wide (the paper's
%   0.9\textwidth, with \textwidth = 15 cm) and HEIGHTCM tall (default:
%   keep F's aspect ratio). Axis labels and titles become 10 pt (the 10 pt
%   caption font of the article class), tick labels, legends and colorbars
%   9 pt. Export with EXPORTGRAPHICS(F, FILE, 'Resolution', 300) and
%   include the PNG at width 0.9\textwidth, so it prints at about 1:1 and
%   the font sizes are the printed ones.
%
%   See also EXPORTPAPERFIGURES, PLOTENERGYCURVES, PLOTKAPPACURVES.

WidthCm  = 13.5;
LabelPt  = 10;
TickPt   = 9;

oldUnits = f.Units;
f.Units = 'centimeters';
pos = f.Position;
if nargin < 2 || isempty(HeightCm)
    HeightCm = WidthCm * pos(4) / pos(3);
end
f.Position = [2, 2, WidthCm, HeightCm];
f.Units = oldUnits;
f.Color = 'w';

for ax = findall(f, 'Type', 'axes')'
    ax.FontSize = TickPt;
    ax.XLabel.FontSize = LabelPt;
    ax.YLabel.FontSize = LabelPt;
    ax.ZLabel.FontSize = LabelPt;
    ax.Title.FontSize = LabelPt;
end
for tl = findall(f, 'Type', 'tiledlayout')'
    tl.Title.FontSize = LabelPt;
    tl.XLabel.FontSize = LabelPt;
    tl.YLabel.FontSize = LabelPt;
end
set(findall(f, 'Type', 'legend'), 'FontSize', TickPt);
set(findall(f, 'Type', 'colorbar'), 'FontSize', TickPt);
end

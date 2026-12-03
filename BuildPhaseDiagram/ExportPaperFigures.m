% ExportPaperFigures.m
%
% Export the phase-diagram figures used in the PFC paper to ../Figures,
% from their saved .fig files: titles removed, phase names in the
% legend instead of the code's SG labels (SG 0 = lamellae and SG -17 =
% hexagonal cylinders are code labels, not space groups), sized for print
% with axis labels at the caption size (PAPERFIGURESTYLE), 300 dpi PNG.
% The height is fixed (HeightCm) so the output does not depend on the
% window size MATLAB gives the figure, which differs between desktop and
% batch sessions.
%
%   FilledPhaseDiagram.fig      -> PhaseDiagram.png        (fig:phasediagram)
%   FilledPhaseDiagramLB.fig    -> PhaseDiagramLB.png      (fig:LBphasediagram)
%   CrossingResults.fig         -> ProofLocations.png      (fig:RigEL)
%   ConvexHullPhaseDiagram.fig  -> ConvexHullPhaseDiagram.png (fig:convexhull)
%
% Regenerate the .fig files first with PLOTFILLEDPHASEDIAGRAM,
% PLOTFILLEDPHASEDIAGRAMLB, PLOTCROSSINGRESULTS and PLOTCONVEXHULLPHASEDIAGRAM.

clear;
close all;

outDir = fullfile('..', 'Figures');
HeightCm = 9.64;   % 13.5 cm wide; height as in the paper
jobs = {
    'FilledPhaseDiagram.fig',     'PhaseDiagram.png',           'malpha'
    'FilledPhaseDiagramLB.fig',   'PhaseDiagramLB.png',         'LB'
    'CrossingResults.fig',        'ProofLocations.png',         'malpha'
    'ConvexHullPhaseDiagram.fig', 'ConvexHullPhaseDiagram.png', 'malpha'
    };
names = containers.Map( ...
    {'SG 0', 'SG -17', 'SG 70', 'SG 136', 'SG 221', 'SG 223', 'SG 225', 'SG 229', 'SG 230'}, ...
    {'Lamellae', 'Hex. cylinders', 'O70 (70)', '\sigma (136)', 'sc (221)', ...
     'A15 (223)', 'fcc (225)', 'bcc (229)', 'Double gyroid (230)'});

for j = 1:size(jobs, 1)
    f = openfig(jobs{j, 1}, 'invisible');
    ax = findobj(f, 'Type', 'axes');
    ax = ax(1);
    title(ax, '');
    if strcmp(jobs{j, 3}, 'malpha')
        xlabel(ax, '$m$', 'Interpreter', 'latex');
        ylabel(ax, '$\alpha$', 'Interpreter', 'latex');
    else
        xlabel(ax, '$\gamma$', 'Interpreter', 'latex');
        ylabel(ax, '$\tau$', 'Interpreter', 'latex');
    end
    lg = findobj(f, 'Type', 'legend');
    for L = lg(:)'
        s = L.String;
        for k = 1:numel(s)
            if isKey(names, s{k})
                s{k} = names(s{k});
            end
        end
        L.String = s;
    end
    PaperFigureStyle(f, HeightCm);
    out = fullfile(outDir, jobs{j, 2});
    exportgraphics(f, out, 'Resolution', 300);
    close(f);
    fprintf('Exported %s\n', out);
end

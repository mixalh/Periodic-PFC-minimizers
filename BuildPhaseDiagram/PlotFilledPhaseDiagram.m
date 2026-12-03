% PlotFilledPhaseDiagram.m
%
% Native (m,alpha)-coordinate phase diagram: colors every grid point by
% whichever SG (or the uniform state) has the TRUE minimal energy there
% (BUILDPHASEDIAGRAMRASTER.M), with the verified equi-energy curves from
% BUILDEQUIENERGYCURVES.M drawn crisply on top, restricted to where
% they're a genuine global minimum (FILTERCURVETOMINIMAL.M) -- rather
% than FILLWINNINGREGIONS.M's hand-stitched polygons built from the
% discrete, noisy EnergyIntersections.mat crossings (that script's own
% comments document a long history of hull hacks, alpha/m cutoffs, and
% self-intersecting-polygon debugging to work around exactly the
% sparsity/noise this sidesteps entirely).
%
% See PLOTFILLEDPHASEDIAGRAMLB.M for the same data in Landau-Brazovskii
% (gamma,tau) coordinates, for direct comparison.
%
% INPUT   EnergySurface.mat (via BUILDENERGYSURFACE, built/cached if
%          missing), CoexistenceCurves.mat (optional -- the curve overlay
%          is skipped with a warning if not found, the fill still works)
% OUTPUT  FilledPhaseDiagram.fig / .png
%
% See also BUILDPHASEDIAGRAMRASTER, FILTERCURVETOMINIMAL,
% FINDCOEXISTENCEBRIDGES, ISCURVEPOINTGLOBALLYMINIMAL, BUILDENERGYSURFACE,
% PFCUNIFORMBULKENERGY, FILLWINNINGREGIONS, PLOTEQUIENERGYVSINTERSECTIONS,
% BUILDEQUIENERGYCURVES, PLOTFILLEDPHASEDIAGRAMLB.

clear;
close all;

Surface = BuildEnergySurface();
[M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface);
nSG = numel(AllSG);

%% Plot: raster fill, then the verified equi-energy curves on top
figure('Position', [100, 100, 1200, 800]);
hold on;

colormap(cmap);
WinnerPlot = Winner;
WinnerPlot(Winner == uniform_code) = NaN;   % uniform state: not coloured
pcolor(M, A, WinnerPlot);
shading flat;
clim([0.5, nSG + 1.5]);

% Legend: only the SGs that actually win somewhere in the fill; the
% uniform state is left uncoloured (white, see WinnerPlot above).
legend_handles = gobjects(0);
legend_labels  = {};
for i = 1:nSG
    if ~any(Winner(:) == i)
        continue;
    end
    legend_handles(end+1) = patch(NaN, NaN, cmap(i,:)); %#ok<AGROW>
    legend_labels{end+1}  = sprintf('SG %g', AllSG(i)); %#ok<AGROW>
end
legend_handles(end+1) = patch(NaN, NaN, [1 1 1], 'EdgeColor', [0 0 0]);
legend_labels{end+1}  = 'Uniform';

if exist('CoexistenceCurves.mat', 'file')
    CC = load('CoexistenceCurves.mat', 'CoexistenceCurves');
    AllSGForMinimality = unique([AllSG, -99]);
    % Filtered to genuine boundary stretches and joined at triple points.
    Lines = PhaseBoundaryLines(Surface, AllSGForMinimality, CC.CoexistenceCurves);
    for i = 1:numel(Lines)
        Mplot = Lines{i}(1, :);
        Aplot = Lines{i}(2, :);
        plot(Mplot, Aplot, 'k-', 'LineWidth', 1.2);
    end
else
    warning('PlotFilledPhaseDiagram:noCurves', ...
        'CoexistenceCurves.mat not found -- showing the fill with no boundary overlay. Run BuildEquiEnergyCurves.m for the overlay.');
end

xlabel('m (mean)', 'FontSize', 14);
ylabel('\alpha', 'FontSize', 14);
title('Phase Diagram (pointwise global-minimum fill)', 'FontSize', 16);
xlim([0, max(M(:))]);
ylim([0, 1]);
grid on;
legend(legend_handles, legend_labels, 'Location', 'eastoutside');
hold off;

savefig('FilledPhaseDiagram.fig');
saveas(gcf, 'FilledPhaseDiagram.png');
fprintf('Saved FilledPhaseDiagram.fig / .png\n');

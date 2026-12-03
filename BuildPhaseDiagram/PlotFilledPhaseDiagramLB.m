% PlotFilledPhaseDiagramLB.m
%
% SAME pointwise global-minimum fill and curve data as
% PLOTFILLEDPHASEDIAGRAM.M (BUILDPHASEDIAGRAMRASTER.M/
% FILTERCURVETOMINIMAL.M -- nothing is recomputed differently), just
% drawn in Landau-Brazovskii (gamma,tau) coordinates instead of this
% problem's native (m,alpha), for direct comparison against the native
% plot and against LB-convention figures in the literature.
%
% MAP (LB_to_PFC_A15_sigma_notes.tex Sec.2, positive-mass branch -- the
% same one LBTARGETFORSG.M/LBTARGETRANGEFORSG.M already use elsewhere in
% this codebase, so this plot's axes are consistent with every other LB
% reference already in the project):
%     m = gamma/sqrt(6),  alpha = gamma^2/2 - tau
% Inverted here (native -> LB):
%     gamma = m*sqrt(6),  tau = gamma^2/2 - alpha = 3*m^2 - alpha
% The LB line tau=0 is exactly alpha=3*m^2 in native coordinates.
%
% INPUT   EnergySurface.mat (via BUILDENERGYSURFACE, built/cached if
%          missing), CoexistenceCurves.mat (optional -- the curve overlay
%          is skipped with a warning if not found, the fill still works)
% OUTPUT  FilledPhaseDiagramLB.fig / .png
%
% See also PLOTFILLEDPHASEDIAGRAM, BUILDPHASEDIAGRAMRASTER,
% FILTERCURVETOMINIMAL, LBTARGETFORSG, LBTARGETRANGEFORSG,
% LB_to_PFC_A15_sigma_notes.tex.

clear;
close all;

Surface = BuildEnergySurface();
[M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface);
nSG = numel(AllSG);

Gamma = M * sqrt(6);
Tau   = Gamma.^2 / 2 - A;   % == 3*M.^2 - A

%% Plot: raster fill, then the verified equi-energy curves on top
figure('Position', [100, 100, 1200, 800]);
hold on;

colormap(cmap);
WinnerPlot = Winner;
WinnerPlot(Winner == uniform_code) = NaN;   % uniform state: not coloured
pcolor(Gamma, Tau, WinnerPlot);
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
        gammaPlot = Mplot * sqrt(6);
        tauPlot   = gammaPlot.^2 / 2 - Aplot;
        plot(gammaPlot, tauPlot, 'k-', 'LineWidth', 1.2);
    end
else
    warning('PlotFilledPhaseDiagramLB:noCurves', ...
        'CoexistenceCurves.mat not found -- showing the fill with no boundary overlay. Run BuildEquiEnergyCurves.m for the overlay.');
end

% tau=0 reference line (the LB line LBTargetForSG.m's own search points
% sit on) -- drawn across the actual gamma range present, not guessed.
gamma_lim = [min(Gamma(:)), max(Gamma(:))];
plot(gamma_lim, [0, 0], ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);

xlabel('\gamma', 'FontSize', 14);
ylabel('\tau', 'FontSize', 14);
title('Phase Diagram (pointwise global-minimum fill) -- Landau-Brazovskii coordinates', 'FontSize', 15);
grid on;
legend(legend_handles, legend_labels, 'Location', 'eastoutside');
hold off;

savefig('FilledPhaseDiagramLB.fig');
saveas(gcf, 'FilledPhaseDiagramLB.png');
fprintf('Saved FilledPhaseDiagramLB.fig / .png\n');

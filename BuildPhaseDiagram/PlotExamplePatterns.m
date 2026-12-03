% PlotExamplePatterns.m
%
% Figure fig:examples of the PFC paper (Figures/Examples.png): a 3x3 grid
% with one cell of each optimal pattern in the phase diagram -- lamellae,
% hexagonal cylinders, O70, double gyroid, sigma, A15, bcc, fcc and simple
% cubic. Lamellae and cylinders are repeated along their trivial directions.
%
% Each pattern is taken at a representative point of its own region in
% the POINTWISE phase diagram (BUILDPHASEDIAGRAMRASTER, as in
% fig:phasediagram): the alpha slice where the region is widest in m, at
% the middle of that run. The solution is read from the corresponding
% MBranch_alpha_*.mat file (nearest m on that SG's branch).
%
% The minority domains are low-u (all of these patterns have m > 0), so
% -u is plotted (PLOTSOLUTION) with the isosurface halfway between min(u)
% and max(u): solids are the regions u < (min u + max u)/2.
%
% INPUT   EnergySurface.mat (BUILDENERGYSURFACE), MBranch_alpha_*.mat
% OUTPUT  ../Figures/Examples.png
%
% See also PLOTSOLUTION, PLOTISOSURF, BUILDPHASEDIAGRAMRASTER,
% EXPORTPAPERFIGURES.

clear;
close all;
addpath(fullfile('..', 'Graphics'));

% SG, panel title (names as in the phase-diagram legends), row by row
Panels = {
    0,   'Lamellae'
    -17, 'Hex. cylinders'
    70,  'O70 (70)'
    230, 'Double gyroid (230)'
    136, '\sigma (136)'
    223, 'A15 (223)'
    229, 'bcc (229)'
    225, 'fcc (225)'
    221, 'sc (221)'
    };
GridSize   = [3, 3];          % rows, columns of panels
Resolution = [24 24 24];      % minimum Fourier half-width for the real-space grid
% Lamellae (1D) and cylinders (2D) are constant along their trivial
% directions, which PLOTSOLUTION gives length 1: repeat the cell there to
% get a box about one (rectangular) cell deep. Lamellae are viewed from
% the other side so their large faces catch the light.
LamellaePeriods = 2;          % periods shown across the lamellae
LamellaeView    = [37.5, 30];
outFile    = fullfile('..', 'Figures', 'Examples.png');

%% Representative point of each phase region
Surface = BuildEnergySurface();
[M, A, Winner, AllSG] = BuildPhaseDiagramRaster(Surface);
nP = size(Panels, 1);
pick = nan(nP, 2);                          % [m, alpha]
for p = 1:nP
    k = find(AllSG == Panels{p, 1});
    best = 0;
    for r = 1:size(M, 1)
        c = find(Winner(r, :) == k);
        if isempty(c), continue; end
        br = [0, find(diff(c) > 1), numel(c)];
        [~, j] = max(diff(br));
        run = c(br(j)+1:br(j+1));           % longest contiguous run in this row
        width = M(r, run(end)) - M(r, run(1));
        if width > best
            best = width;
            pick(p, :) = [M(r, round(mean(run))), A(r, 1)];
        end
    end
    if isnan(pick(p, 1))
        error('PlotExamplePatterns:noRegion', 'SG %d never wins in the phase diagram.', Panels{p, 1});
    end
end

%% Load the solutions
[root, files] = FindMBranchFiles('');       % prefers *_refined.mat where present
fileAlpha = cellfun(@(s) sscanf(s, 'MBranch_alpha_%f'), {files.name});
Sol = struct('SG', {}, 'm', {}, 'alpha', {}, 'c', {}, 'kappa', {});
for p = 1:nP
    [~, j] = min(abs(fileAlpha - pick(p, 2)));
    T = load(fullfile(root, files(j).name), 'MBranch');
    i = find([T.MBranch.SG] == Panels{p, 1}, 1);
    b = T.MBranch(i).branch;
    [~, q] = min(abs([b.m] - pick(p, 1)));
    par = b(q).parameters;
    if isfield(par, 'numerics'), sz = par.numerics; else, sz = par.sizing; end
    Sol(p) = struct('SG', Panels{p, 1}, 'm', b(q).m, 'alpha', fileAlpha(j), ...
        'c', reducedtofull(b(q).x.b, sz, par.problem), 'kappa', b(q).x.kappa);
    fprintf('SG %3d: alpha = %.4f, m = %.4f, kappa = %s\n', Sol(p).SG, Sol(p).alpha, Sol(p).m, ...
        mat2str(Sol(p).kappa(:)', 3));
end

%% Plot
f = figure('Position', [100, 100, 1500, 1450], 'Color', 'w');
tl = tiledlayout(f, GridSize(1), GridSize(2), 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:nP
    nexttile(tl);
    c = Sol(p).c;
    u = real(numel(c) * ifftn(ifftshift(c)));
    level = (min(u(:)) + max(u(:))) / 2;
    period = 2*pi / sqrt(Sol(p).kappa(1));
    switch symmetrycharacteristics(Sol(p).SG).dim
        case 1
            depth = round(LamellaePeriods * period * 0.75);
            plotsolution(-c, Sol(p).kappa, Sol(p).SG, -level, [LamellaePeriods depth depth], ...
                [Resolution(1) 0 0], LamellaeView);
        case 2
            % the rectangular cell of the hexagonal lattice is 2*period wide
            plotsolution(-c, Sol(p).kappa, Sol(p).SG, -level, [1 1 round(period)], ...
                [Resolution(1:2) 0]);
        otherwise
            plotsolution(-c, Sol(p).kappa, Sol(p).SG, -level, [1 1 1], Resolution);
    end
    axis off;
    title(Panels{p, 2}, 'FontSize', 16);
end
PaperFigureStyle(f, 9.9);   % fixed height: the window size varies by session
exportgraphics(f, outFile, 'Resolution', 300);
fprintf('Exported %s\n', outFile);

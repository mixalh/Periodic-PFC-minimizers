% PlotBranchCurves.m
%
% Energy and length scales along the m-sweeps at two values of alpha, for
% the PFC paper:
%   Energy_Curves.png (fig:EnergyCurves): top, E_m against m for every
%                                         branch; bottom, a zoom (window
%                                         Zoom) on the sphere phases near
%                                         the uniform state, plotting E_m
%                                         minus the lowest energy at the
%                                         same m over all branches and the
%                                         uniform state (the phase-diagram
%                                         envelope), so that the minimizer
%                                         lies on the m axis;
%   Kappa_Curves.png  (fig:KappaCurves):  kappa_j against m for every branch
%                                         (J values per branch for a group
%                                         with J length scales).
% Each panel shows one alpha slice (the MBranch_alpha_*.mat file nearest
% Alphas below). The phases of the phase diagram have the colours of
% Figure 1 (BUILDPHASEDIAGRAMRASTER); all other continued space groups are
% grey. Only the points the phase diagram uses are drawn: EXTENDINM drops
% the sheets past the first fold with E_m > 0 and those whose kappa leaves
% the starting segment's. Dashed: the uniform state E_m = 0; dotted: its
% linear stability boundary m = sqrt(alpha/3).
%
% INPUT   MBranch_alpha_*.mat (BUILDMBRANCHESBYALPHA_PSAC)
% OUTPUT  ../Figures/Energy_Curves.png, Kappa_Curves.png
%
% See also PAPERFIGURESTYLE, BUILDPHASEDIAGRAMRASTER, REPRODUCEPAPER.

clear;
close all;

Alphas = [0.01, 0.5];
Zoom   = [0.045, 0.075, 8e-6    % per alpha: m-window and E_m - min E_m cap
          0.33,  0.53,  5e-4];
OutDir = fullfile('..', 'Figures');

% SG, name, colour (colours as in BUILDPHASEDIAGRAMRASTER)
Phases = {
      0, 'Lamellae',       [0.0, 0.4, 0.8]
    -17, 'Hex. cylinders', [0.8, 0.4, 0.0]
     70, 'O70',            [0.8, 0.0, 0.0]
    230, 'Double gyroid',  [0.0, 0.6, 0.0]
    229, 'bcc',            [0.6, 0.0, 0.8]
    223, 'A15',            [0.55, 0.45, 0.0]
    136, '\sigma',         [0.85, 0.1, 0.55]
    225, 'fcc',            [0.0, 0.6, 0.6]
    221, 'sc',             [0.45, 0.25, 0.05]
    };
OtherColour = [0.7, 0.7, 0.7];

F = dir('MBranch_alpha_*.mat');
F = F(~cellfun('isempty', regexp({F.name}, '^MBranch_alpha_\d+\.\d{8}\.mat$', 'once')));
A = cellfun(@(s) sscanf(s, 'MBranch_alpha_%f.mat'), {F.name});

% branches of each slice: m, E_m, kappa (J x N), in continuation order,
% with NaN at gaps left by dropped points
Slices = struct('alpha', {}, 'zoom', {}, 'SG', {}, 'm', {}, 'E', {}, 'K', {}, 'dE', {});
for s = 1:numel(Alphas)
    [~, j] = min(abs(A - Alphas(s)));
    T = load(F(j).name, 'MBranch');
    Slices(s).alpha = A(j);
    Slices(s).zoom  = Zoom(s, :);
    % lowest energy on the shared m-grid: every space group's envelope
    % (MBranch.E, as in the phase diagram) and the uniform state (0)
    mg = T.MBranch(1).m(:)';
    Eg = zeros(1, numel(mg));
    for k = 1:numel(T.MBranch)
        e = T.MBranch(k).E(:)';
        Eg(1:numel(e)) = min(Eg(1:numel(e)), e, 'omitnan');
    end
    mrange = max(mg) - min(mg);
    for k = 1:numel(T.MBranch)
        br = T.MBranch(k).branch;
        if numel(br) < 2, continue; end
        m = [br.m];
        E = [br.E];
        K = cell2mat(arrayfun(@(b) b.x.kappa(:), br, 'UniformOutput', false));
        gap = find(abs(diff(m)) > 0.03 * mrange);   % points dropped by the masks
        for g = fliplr(gap)
            m = [m(1:g), NaN, m(g+1:end)];
            E = [E(1:g), NaN, E(g+1:end)];
            K = [K(:, 1:g), NaN(size(K, 1), 1), K(:, g+1:end)];
        end
        Slices(s).SG{end+1} = T.MBranch(k).SG;
        Slices(s).m{end+1}  = m;
        Slices(s).E{end+1}  = E;
        Slices(s).K{end+1}  = K;
        Slices(s).dE{end+1} = E - interp1(mg, Eg, m, 'linear', 0);
    end
    fprintf('alpha = %.4f: %d branches (%s)\n', A(j), numel(Slices(s).SG), F(j).name);
end

local_plot(Slices, Phases, OtherColour, {'E', 'dE'}, {'$E_m$', '$E_m - \min E_m$'}, ...
    fullfile(OutDir, 'Energy_Curves.png'), 11.5);
local_plot(Slices, Phases, OtherColour, {'K'}, {'$\kappa_j$'}, ...
    fullfile(OutDir, 'Kappa_Curves.png'), 7.5);

%% ========================================================================
function local_plot(Slices, Phases, OtherColour, Fields, YLabels, OutFile, HeightCm)
f = figure('Visible', 'off', 'Color', 'w');
nr = numel(Fields);
nc = numel(Slices);
tl = tiledlayout(f, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
present = false(size(Phases, 1), 1);
hasOther = false;
for r = 1:nr
    Field = Fields{r};
    for s = 1:nc
        S = Slices(s);
        ax = nexttile(tl);
        hold(ax, 'on');
        sgs = [S.SG{:}];
        isPhase = ismember(sgs, [Phases{:, 1}]);
        % grey first, phases on top in legend order
        for k = find(~isPhase)
            plot(ax, S.m{k}, S.(Field){k}, '-', 'Color', OtherColour, 'LineWidth', 0.6);
            hasOther = true;
        end
        for p = 1:size(Phases, 1)
            k = find(sgs == Phases{p, 1}, 1);
            if isempty(k), continue; end
            plot(ax, S.m{k}, S.(Field){k}, '-', 'Color', Phases{p, 3}, 'LineWidth', 1.1);
            present(p) = true;
        end
        mmax = max(cellfun(@(v) max(v, [], 'omitnan'), S.m));
        switch Field
            case 'E'
                yline(ax, 0, 'k--', 'LineWidth', 0.6);
            case 'K'
                % kappa reaches 1 (lamellae, cylinders, sc): keep those
                % curves off the frame
                ylim(ax, [0, 1.1]);
        end
        xline(ax, sqrt(S.alpha / 3), 'k:', 'LineWidth', 0.8);
        if strcmp(Field, 'dE')
            xlim(ax, S.zoom(1:2));
            ylim(ax, [0, S.zoom(3)]);
        else
            xlim(ax, [0, 1.02 * mmax]);
        end
        box(ax, 'on');
        if r == nr
            xlabel(ax, '$m$', 'Interpreter', 'latex');
        end
        if s == 1
            ylabel(ax, YLabels{r}, 'Interpreter', 'latex');
        end
        if r == 1
            title(ax, sprintf('$\\alpha = %.2f$', S.alpha), 'Interpreter', 'latex');
        end
    end
end
% one legend for all panels: the phases shown, then the grey branches
hs = gobjects(0);
labels = {};
for p = find(present)'
    hs(end+1) = plot(nan, nan, '-', 'Color', Phases{p, 3}, 'LineWidth', 1.1); %#ok<AGROW>
    labels{end+1} = Phases{p, 2}; %#ok<AGROW>
end
if hasOther
    hs(end+1) = plot(nan, nan, '-', 'Color', OtherColour, 'LineWidth', 0.6);
    labels{end+1} = 'other groups';
end
lg = legend(hs, labels, 'Orientation', 'horizontal', 'NumColumns', 5, 'Box', 'off');
lg.ItemTokenSize = [14, 18];
lg.Layout.Tile = 'south';
PaperFigureStyle(f, HeightCm);
exportgraphics(f, OutFile, 'Resolution', 300);
close(f);
fprintf('Saved %s\n', OutFile);
end

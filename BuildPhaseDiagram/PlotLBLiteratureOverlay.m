% PlotLBLiteratureOverlay.m
%
% The paper's phase diagram in Landau-Brazovskii coordinates (as drawn by
% PLOTFILLEDPHASEDIAGRAMLB, same raster, colours and boundary lines) with
% the published mean-field LB phase boundaries of Zhang et al. drawn on
% top, and the difference between corresponding boundaries.
%
% LB ENERGY of the paper (Section 4, eq. (LB)):
%     E_LB = mean[ ((Lap+1)phi)^2/2 + tau phi^2/2 - gamma phi^3/6 + phi^4/24 ],
%     mean(phi) = 0,  gamma = sqrt(6) m,  tau = 3 m^2 - alpha.
% SOURCE  Zhang, Cui, Jiang, Shi, Zhang, Yin & Zhang, Phys. Rev. Research 8,
%   013196 (2026), Fig. 1. Their energy (Eq. (2)) is identical to E_LB, so
%   (gamma, tau) are unchanged. The boundaries were digitised from the
%   vector paths of that figure into data/LB_Zhang2026_Fig1.csv (columns
%   gamma_src, tau_src = the source's axes, gamma, tau = the paper's,
%   phase1, phase2).
%
% FIGURE  (a) the whole computed strip gamma^2/2-1 <= tau < gamma^2/2
%   (thin grey parabolas = its edges alpha = 0 and alpha = 1); (b) zoom on
%   the lamellae / O70 / gyroid / cylinder region.
% NUMBERS For each boundary present in the paper and in the source, the
%   difference source - paper in gamma at fixed tau (steep boundaries)
%   or in tau at fixed gamma (flat ones), at the source's points inside
%   the strip; triple points; crossings of the line tau = 0.
%
% INPUT   EnergySurface.mat, CoexistenceCurves.mat (this folder, read only),
%         ../data/LB_Zhang2026_Fig1.csv
% OUTPUT  ../Figures/PhaseDiagramLBZhang.png (fig:LBoverlay),
%         ../Figures/LBLiteratureComparison.csv, .._TriplePoints.csv
%
% RUN     from the repository root:  addpath(genpath(pwd)); PlotLBLiteratureOverlay
%
% See also PLOTFILLEDPHASEDIAGRAMLB, PHASEBOUNDARYLINES,
% FILTERCURVETOMINIMAL, PAPERFIGURESTYLE, PLOTPFCVSOKOVERLAY.

clear;
close all;

Here    = fileparts(mfilename('fullpath'));
DataDir = fullfile(Here, '..', 'data');
OutDir  = fullfile(Here, '..', 'Figures');
if ~exist(OutDir, 'dir'), mkdir(OutDir); end
Tag     = '';

%% ------------------------------------------------------------ paper data
if ~exist(fullfile(Here, 'EnergySurface.mat'), 'file') || ...
        ~exist(fullfile(Here, 'CoexistenceCurves.mat'), 'file')
    error('PlotLBLiteratureOverlay:noData', ...
        'EnergySurface.mat and CoexistenceCurves.mat are needed in %s (this script never rebuilds them).', Here);
end
Surface = BuildEnergySurface('', fullfile(Here, 'EnergySurface.mat'));
[M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface);
nSG = numel(AllSG);
Labs = [AllSG, -99];
AllSGm = unique([AllSG, -99]);
CC = load(fullfile(Here, 'CoexistenceCurves.mat'), 'CoexistenceCurves');
Curves = CC.CoexistenceCurves;
Lines = PhaseBoundaryLines(Surface, AllSGm, Curves);

% phase names of the sources -> SG codes of the paper (-99 = uniform)
Code = containers.Map({'LAM', 'HEX', 'O70', 'DG', 'BCC', 'SIGMA', 'A15', 'FCC', 'SC', 'DIS'}, ...
                      {0, -17, 70, 230, 229, 136, 223, 225, 221, -99});

%% -------------------------------------------------------- literature data
Src = struct('name', {}, 'file', {}, 'style', {}, 'T', {});
cand = {
    'Zhang et al. (2026)',        'LB_Zhang2026_Fig1.csv',      '--'};
for s = 1:size(cand, 1)
    f = fullfile(DataDir, cand{s, 2});
    if ~exist(f, 'file'), continue; end
    T = readtable(f, 'TextType', 'char');
    T.pair = strcat(T.phase1, '|', T.phase2);
    if ismember('stroke', T.Properties.VariableNames), T.grp = T.stroke; else, T.grp = T.curve; end
    Src(end+1) = struct('name', cand{s, 1}, 'file', cand{s, 2}, 'style', cand{s, 3}, 'T', T); %#ok<SAGROW>
end
if isempty(Src)
    error('PlotLBLiteratureOverlay:noLit', 'No literature CSV found in %s.', DataDir);
end

%% ------------------------------------- paper boundary points, by pair
% FilterCurveToMinimal stretches of each coexistence curve; for the
% comparison only the points with the pair's two phases on either side in
% the raster (as in PLOTPFCVSOKOVERLAY), kept in curve order (NaN gaps)
PB = containers.Map();       % key 'sgA|sgB' (sorted) -> [gamma; tau] with NaN gaps
for i = 1:numel(Curves)
    C = Curves(i);
    pr = sort([C.SG1, C.SG2]);
    key = sprintf('%g|%g', pr);
    [Mp, Ap] = FilterCurveToMinimal(Surface, AllSGm, C);
    if isempty(Mp), continue; end
    ok = ~isnan(Mp) & Ap > 0;
    idx = find(ok);
    ok(idx) = local_on_raster_boundary(Mp(idx), Ap(idx), pr, M, A, Winner, Labs);
    Mr = Mp; Mr(~ok) = NaN;
    g = sqrt(6) * Mr(:)'; t = 3 * Mr(:)'.^2 - Ap(:)';
    if isKey(PB, key)
        PB(key) = [PB(key), [NaN; NaN], [g; t]];
    else
        PB(key) = [g; t];
    end
end

%% --------------------------------------------------------- comparison
% For each source boundary A|B and each of its points inside the strip:
% dgamma = gamma_src - gamma_paper at the same tau, dtau = tau_src -
% tau_paper at the same gamma (nearest crossing of the paper's A|B
% boundary, |d| < 0.1), and the distance to the paper's A|B polyline.
% Where the paper has no A|B boundary at that height, the source boundary
% is compared with the paper's boundaries listed in Subst (the paper's O70
% wedge separates lamellae from cylinders and gyroid there).
Subst = containers.Map({'HEX|LAM', 'DG|LAM', 'DG|O70'}, ...
    {{'LAM|O70', 'HEX|O70'}, {'LAM|O70', 'DG|O70'}, {'HEX|O70', 'DG|HEX'}});
inStrip = @(g, t) (g.^2 / 2 - t) > 0 & (g.^2 / 2 - t) <= 1;
Cmp = {};
fprintf('\nDifference source - paper at the source''s points inside the strip 0 < alpha <= 1\n');
fprintf('%-27s %-9s %-9s %4s | %-23s | %-23s | %-15s | %s\n', 'source', 'boundary', 'paper', 'n', ...
    'dgamma: med|.| max|.| mean', 'dtau: med|.| max|.| mean', 'dist: med max', 'tau range, gamma range');
for s = 1:numel(Src)
    T = Src(s).T;
    pairs = unique(T.pair, 'stable');
    for p = 1:numel(pairs)
        r = strcmp(T.pair, pairs{p});
        g = T.gamma(r); t = T.tau(r);
        in = inStrip(g, t);
        targets = pairs(p);
        if isKey(Subst, pairs{p}), targets = [targets, Subst(pairs{p})]; end %#ok<AGROW>
        for q = 1:numel(targets)
            ph = split(targets{q}, '|');
            key = sprintf('%g|%g', sort([Code(ph{1}), Code(ph{2})]));
            if ~isKey(PB, key) || ~any(in), continue; end
            P = PB(key);
            dG = nan(size(g)); dT = nan(size(g)); dist = nan(size(g));
            for k = find(in)'
                dG(k) = local_cross(P(2, :), P(1, :), t(k), g(k));
                dT(k) = local_cross(P(1, :), P(2, :), g(k), t(k));
                dist(k) = local_dist(P, [g(k); t(k)]);
            end
            dG(abs(dG) > 0.1) = NaN; dT(abs(dT) > 0.1) = NaN;
            v = ~isnan(dG) | ~isnan(dT);
            if ~any(v), continue; end
            st = @(d) [median(abs(d), 'omitnan'), max(abs(d), [], 'omitnan'), mean(d, 'omitnan')];
            row = [{Src(s).name, pairs{p}, targets{q}, nnz(v)}, num2cell([st(dG(v)), st(dT(v)), ...
                median(dist(v)), max(dist(v)), min(t(v)), max(t(v)), min(g(v)), max(g(v))])];
            fprintf(['%-27s %-9s %-9s %4d | %7.4f %7.4f %+7.4f | %7.4f %7.4f %+7.4f | %7.4f %7.4f | ', ...
                '[%.3f,%.3f] [%.3f,%.3f]\n'], row{:});
            Cmp(end+1, :) = row; %#ok<SAGROW>
        end
    end
end
CmpT = cell2table(Cmp, 'VariableNames', {'source', 'boundary', 'paper_boundary', 'n', ...
    'dgamma_median_abs', 'dgamma_max_abs', 'dgamma_mean', 'dtau_median_abs', 'dtau_max_abs', ...
    'dtau_mean', 'dist_median', 'dist_max', 'tau_min', 'tau_max', 'gamma_min', 'gamma_max'});
writetable(CmpT, fullfile(OutDir, ['LBLiteratureComparison' Tag '.csv']));

%% ------------------------------------------------------- triple points
Triples = {
    {'LAM', 'HEX', 'DG'}, {'LAM', 'HEX', 'O70'}, {'LAM', 'O70', 'DG'}, {'O70', 'DG', 'HEX'}, ...
    {'BCC', 'HEX', 'SIGMA'}, {'HEX', 'SIGMA', 'A15'}, {'SIGMA', 'A15', 'FCC'}, ...
    {'BCC', 'SIGMA', 'DIS'}, {'SIGMA', 'FCC', 'DIS'}};
TP = {};
fprintf('\nTriple points (gamma, tau)\n');
for q = 1:numel(Triples)
    ph = Triples{q};
    % paper
    sets = cell(1, 3);
    for j = 1:3
        a = ph{j}; b = ph{mod(j, 3) + 1};
        key = sprintf('%g|%g', sort([Code(a), Code(b)]));
        if isKey(PB, key), sets{j} = PB(key); end
    end
    pp = local_triple(sets);
    TP(end+1, :) = {strjoin(ph, '/'), 'paper', pp(1), pp(2)}; %#ok<SAGROW>
    line = sprintf('  %-16s paper (%.3f, %+.3f)', strjoin(ph, '/'), pp);
    for s = 1:numel(Src)
        T = Src(s).T;
        sets = cell(1, 3);
        for j = 1:3
            pr = sort({ph{j}, ph{mod(j, 3) + 1}});
            r = strcmp(T.pair, [pr{1} '|' pr{2}]);
            if any(r), sets{j} = [T.gamma(r)'; T.tau(r)']; end
        end
        lp = local_triple(sets);
        TP(end+1, :) = {strjoin(ph, '/'), Src(s).name, lp(1), lp(2)}; %#ok<SAGROW>
        line = [line, sprintf('   %s (%.3f, %+.3f)', strtok(Src(s).name), lp)]; %#ok<AGROW>
    end
    fprintf('%s\n', line);
end
writetable(cell2table(TP, 'VariableNames', {'phases', 'source', 'gamma', 'tau'}), ...
    fullfile(OutDir, ['LBLiteratureComparison_TriplePoints' Tag '.csv']));

% crossings of tau = 0 (sigma and A15 seeds of numerics.tex at gamma = 0.95, 1.35)
fprintf('\nBoundaries crossing tau = 0 (gamma):\n');
for key = PB.keys
    P = PB(key{1});
    x = local_all_cross(P(2, :), P(1, :), 0);
    if ~isempty(x), fprintf('  paper  %-10s %s\n', key{1}, mat2str(round(x, 3))); end
end
for s = 1:numel(Src)
    T = Src(s).T;
    for pr = unique(T.pair)'
        for gq = unique(T.grp(strcmp(T.pair, pr{1})))'
            r = strcmp(T.pair, pr{1}) & T.grp == gq;
            x = local_all_cross(T.tau(r)', T.gamma(r)', 0);
            if ~isempty(x), fprintf('  %-6s %-12s %s\n', strtok(Src(s).name), pr{1}, mat2str(round(x, 3))); end
        end
    end
end

% the paper's own phase at the seeds and along tau = 0
Gs = sqrt(6) * M; Ts = 3 * M.^2 - A;
for gq = [0.95 1.35]
    [~, k] = min((Gs(:) - gq).^2 + Ts(:).^2);
    fprintf('  paper phase at (gamma, tau) = (%.2f, 0): SG %g\n', gq, Labs(Winner(k)));
end
gl = 0:0.005:1.8; wl = nan(size(gl));
for k = 1:numel(gl)
    [dm, j] = min((Gs(:) - gl(k)).^2 + Ts(:).^2);
    if dm < 1e-4, wl(k) = Labs(Winner(j)); end
end
ch = find(diff(wl) ~= 0 & ~isnan(wl(1:end-1)) & ~isnan(wl(2:end)));
fprintf('  paper phase changes along tau = 0 (raster, +-0.005): %s\n', ...
    strjoin(arrayfun(@(k) sprintf('%g->%g at %.3f', wl(k), wl(k+1), gl(k) + 0.0025), ch, 'UniformOutput', false), ', '));

%% -------------------------------------------------------------- figure
names = containers.Map( ...
    {0, -17, 70, 136, 221, 223, 225, 229, 230}, ...
    {'Lamellae', 'Hex. cylinders', 'O70 (70)', '\sigma (136)', 'sc (221)', ...
     'A15 (223)', 'fcc (225)', 'bcc (229)', 'Double gyroid (230)'});
Gamma = M * sqrt(6);
Tau   = Gamma.^2 / 2 - A;
WinnerPlot = Winner; WinnerPlot(Winner == uniform_code) = NaN;

f = figure('Position', [100, 100, 1200, 640], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
Lim = {[0 2], [-1 0.8]; [0.15 0.55], [-0.42 -0.08]};
hSrc = gobjects(1, numel(Src));
for pnl = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    pcolor(ax, Gamma, Tau, WinnerPlot); shading(ax, 'flat');
    colormap(ax, cmap); clim(ax, [0.5, nSG + 1.5]);
    for i = 1:numel(Lines)
        g = Lines{i}(1, :) * sqrt(6);
        hPap = plot(ax, g, g.^2 / 2 - Lines{i}(2, :), 'k-', 'LineWidth', 1.2);
    end
    gg = linspace(0, 2, 400);
    plot(ax, gg, gg.^2 / 2, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    plot(ax, gg, gg.^2 / 2 - 1, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.5);
    plot(ax, [0 2], [0 0], ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.0);
    for s = 1:numel(Src)
        T = Src(s).T;
        for pr = unique(T.pair, 'stable')'
            for gq = unique(T.grp(strcmp(T.pair, pr{1})))'
                r = find(strcmp(T.pair, pr{1}) & T.grp == gq);
                g = T.gamma(r); t = T.tau(r);
                br = [0; find(hypot(diff(g), diff(t)) > 0.02); numel(g)];   % break at jumps
                for b = 1:numel(br) - 1
                    k = br(b) + 1:br(b + 1);
                    plot(ax, g(k), t(k), '-', 'Color', 'w', 'LineWidth', 2.4);
                    hSrc(s) = plot(ax, g(k), t(k), Src(s).style, 'Color', [0 0 0], 'LineWidth', 1.1);
                end
            end
        end
    end
    xlim(ax, Lim{pnl, 1}); ylim(ax, Lim{pnl, 2});
    xlabel(ax, '$\gamma$', 'Interpreter', 'latex');
    ylabel(ax, '$\tau$', 'Interpreter', 'latex');
    title(ax, sprintf('(%s)', char('a' + pnl - 1)), 'FontWeight', 'normal');
    box(ax, 'on'); set(ax, 'Layer', 'top');
    if pnl == 1, ax1 = ax; end
end
% legend: phases that win somewhere, then the line types
hL = gobjects(0); sL = {};
order = [0 70 230 -17 229 136 223 225 221];
order = [order(ismember(order, AllSG)), setdiff(AllSG, order, 'stable')];
for sg = order
    i = find(AllSG == sg);
    if ~any(Winner(:) == i), continue; end
    hL(end+1) = patch(ax1, NaN, NaN, cmap(i, :)); %#ok<SAGROW>
    if isKey(names, AllSG(i)), sL{end+1} = names(AllSG(i)); else, sL{end+1} = sprintf('SG %g', AllSG(i)); end %#ok<SAGROW>
end
hL(end+1) = patch(ax1, NaN, NaN, [1 1 1], 'EdgeColor', [0 0 0]); sL{end+1} = 'Uniform';
hL(end+1) = hPap; sL{end+1} = 'This paper';
for s = 1:numel(Src)
    hL(end+1) = hSrc(s); sL{end+1} = Src(s).name; %#ok<SAGROW>
end
lg = legend(ax1, hL, sL, 'NumColumns', 3);
lg.Layout.Tile = 'south';
PaperFigureStyle(f, 11.5);
exportgraphics(f, fullfile(OutDir, 'PhaseDiagramLBZhang.png'), 'Resolution', 300);
fprintf('\nWrote PhaseDiagramLBZhang.png and LBLiteratureComparison*.csv to %s\n', OutDir);

%% ===================================================== local functions
function d = local_cross(X, Y, x0, y0)
% Y - value of the polyline (X, Y) where X = x0, nearest to y0, as y0 - Y
% (source - paper). Segments with a NaN end are skipped.
d = NaN;
s = (X(1:end-1) - x0) .* (X(2:end) - x0) <= 0 & ~isnan(X(1:end-1)) & ~isnan(X(2:end)) ...
    & X(1:end-1) ~= X(2:end);
k = find(s);
if isempty(k), return; end
w = (x0 - X(k)) ./ (X(k + 1) - X(k));
yc = Y(k) + w .* (Y(k + 1) - Y(k));
[~, j] = min(abs(yc - y0));
d = y0 - yc(j);
end

function yc = local_all_cross(X, Y, x0)
s = (X(1:end-1) - x0) .* (X(2:end) - x0) <= 0 & ~isnan(X(1:end-1)) & ~isnan(X(2:end)) ...
    & X(1:end-1) ~= X(2:end);
k = find(s);
w = (x0 - X(k)) ./ (X(k + 1) - X(k));
yc = Y(k) + w .* (Y(k + 1) - Y(k));
end

function d = local_dist(P, q)
% distance from point Q to the polyline P (NaN columns break it)
a = P(:, 1:end-1); b = P(:, 2:end);
ok = all(~isnan([a; b]), 1);
a = a(:, ok); b = b(:, ok);
ab = b - a; L2 = sum(ab.^2, 1); L2(L2 == 0) = eps;
w = min(max(sum((q - a) .* ab, 1) ./ L2, 0), 1);
d = min(sqrt(sum((a + w .* ab - q).^2, 1)));
if isempty(d), d = NaN; end
end

function p = local_triple(sets)
% junction of three boundary point sets: mean of the midpoints of the
% closest pairs of points between the available sets (at least two)
mid = zeros(2, 0);
for a = 1:3
    for b = a + 1:3
        P = sets{a}; Q = sets{b};
        if isempty(P) || isempty(Q), continue; end
        P = P(:, all(~isnan(P), 1)); Q = Q(:, all(~isnan(Q), 1));
        if isempty(P) || isempty(Q), continue; end
        D = (P(1, :)' - Q(1, :)).^2 + (P(2, :)' - Q(2, :)).^2;
        [dm, k] = min(D(:));
        if sqrt(dm) > 0.03, continue; end           % the two do not meet
        [i, j] = ind2sub(size(D), k);
        mid(:, end+1) = (P(:, i) + Q(:, j)) / 2; %#ok<AGROW>
    end
end
if isempty(mid), p = [NaN NaN]; else, p = mean(mid, 2)'; end
end

function tf = local_on_raster_boundary(m, a, pr, M, A, Winner, Labs)
% True where the raster has a phase change within a few cells of (m, a)
% with the two phases PR on either side (as in PLOTPFCVSOKOVERLAY).
la = log(A(:, 1));
tf = false(size(m));
W = 5;
for k = 1:numel(m)
    [~, r] = min(abs(la - log(a(k))));
    c  = m(k) / sqrt(a(k));
    cr = M(r, :) / sqrt(A(r, 1));
    [~, j] = min(abs(cr - c));
    w = Winner(r, max(1, j - W):min(end, j + W));
    sg = unique(Labs(w));
    tf(k) = all(ismember(pr, sg));
end
end

% PlotKappaToZero.m
%
% The kappa -> 0 scaling of the simple cubic (SG 221) branch near the
% uniform transition (fig:kappatozero in the discussion): kappa against
% m* - m and |E_m| against kappa on the dilute part of the branch, at
% alpha = 0.866 and 0.898, with the predicted slopes 2/3 and 3.
%
% The dilute part of the branch is the large-cell sheet that the current
% m-sweeps cut off (PositiveFoldMask, KappaContinuityMask in EXTENDINM), so
% the figure uses the m-sweeps of the March 2026 run, which kept it:
% PriorRun_Mar2026/ExperimentResults/MBranch_alpha_*.mat. Without those
% files the script says so and leaves the existing figure in place.
%
% INPUT   PriorRun_Mar2026/ExperimentResults/MBranch_alpha_*.mat
% OUTPUT  ../Figures/KappaToZero_SG221.png
%
% See also REPRODUCEPAPER.

DataDir = fullfile('PriorRun_Mar2026', 'ExperimentResults');
OutFile = fullfile('..', 'Figures', 'KappaToZero_SG221.png');
Alphas  = [0.866 0.898];

F = dir(fullfile(DataDir, 'MBranch_alpha_*.mat'));
if isempty(F)
    warning('PlotKappaToZero:noData', ...
        'No m-sweeps in %s (March 2026 run): %s not regenerated.', DataDir, OutFile);
    return
end
A = cellfun(@(s) sscanf(s, 'MBranch_alpha_%f.mat'), {F.name});
[A, o] = sort(A);
F = F(o);

fig  = figure('Visible', 'off', 'Color', 'w');
tl   = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1  = nexttile(tl); hold(ax1, 'on');
ax2  = nexttile(tl); hold(ax2, 'on');
cols = [0.0, 0.4, 0.8; 0.85, 0.33, 0.1];
mk   = {'o', 's'};
for s = 1:2
    [~, j] = min(abs(A - Alphas(s)));
    T = load(fullfile(DataDir, F(j).name));
    b = T.MBranch([T.MBranch.SG] == 221).branch;
    m = [b.m];
    k = arrayfun(@(x) x.x.kappa(1), b);
    E = [b.E];
    % dilute part: after the last turn in m, kappa < 0.25 and E < 0
    last = find(diff(m) <= 0, 1, 'last');
    t = (last + 2):numel(m);
    t = t(k(t) < 0.25 & E(t) < 0);
    % background level m* = median of the most dilute profile
    [~, i0] = min(k(t));
    p = b(t(i0)).parameters;
    if isfield(p, 'numerics'), sz = p.numerics; else, sz = p.sizing; end
    u  = BuildRealSol(reducedtofull(b(t(i0)).x.b, sz, p.problem));
    ms = median(u(:));
    fprintf('alpha = %.4f: m* = %.5f, %d points\n', A(j), ms, numel(t));
    lbl = sprintf('$\\alpha = %.3f$', A(j));
    plot(ax1, ms - m(t), k(t), mk{s}, 'Color', cols(s, :), 'MarkerSize', 4, 'DisplayName', lbl);
    plot(ax2, k(t), -E(t), mk{s}, 'Color', cols(s, :), 'MarkerSize', 4, 'DisplayName', lbl);
end
x = logspace(-3.3, -1.7, 10);
plot(ax1, x, 0.04 * (x / 1e-3).^(2/3), 'k--', 'DisplayName', 'slope $2/3$');
x = logspace(-1.7, -0.7, 10);
plot(ax2, x, 8e-7 * (x / 0.02).^3, 'k--', 'DisplayName', 'slope $3$');
set([ax1, ax2], 'XScale', 'log', 'YScale', 'log', 'Box', 'on');
grid(ax1, 'on'); grid(ax2, 'on');
xlabel(ax1, '$m^* - m$', 'Interpreter', 'latex'); ylabel(ax1, '$\kappa$', 'Interpreter', 'latex');
xlabel(ax2, '$\kappa$', 'Interpreter', 'latex');   ylabel(ax2, '$|E_m|$', 'Interpreter', 'latex');
set(ax1, 'XTick', [0.002 0.005 0.01], 'YTick', [0.03 0.05 0.1 0.2]);
set(ax2, 'XTick', [0.03 0.05 0.1 0.2]);
legend(ax1, 'Location', 'northwest', 'Interpreter', 'latex');
legend(ax2, 'Location', 'northwest', 'Interpreter', 'latex');
PaperFigureStyle(fig, 6);
exportgraphics(fig, OutFile, 'Resolution', 300);
close(fig);
fprintf('Saved %s\n', OutFile);

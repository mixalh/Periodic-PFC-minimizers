% PlotCrossingResults.m
%
% Outcome of the change-of-energy-ordering proofs (PROVECROSSING.M via
% PROVECROSSINGSBATCH.M, combined by SUMMARIZECROSSINGS.M), one marker per
% phase-boundary point, drawn over a faded copy of the filled phase
% diagram. The legend gives each outcome and its count:
%   - verified:     E_A - E_B proved > 0 on one side, < 0 on the other;
%   - failures, by type: 'newton failed' is split into
%       degenerate -- every stored pattern at the boundary point is
%                     near-uniform, |b| < AmpDegenerate*sqrt(alpha), and
%                     Newton collapses it to the uniform state: there is no
%                     pattern to continue to either side;
%       other      -- Newton left the pattern's branch for another reason;
%     and 'no sign change', 'gap too small', 'proof failed', 'error' as
%     reported;
%   - pending:      a side still running.
% If the failures sit in a small cluster, an inset zooms in on it.
%
% INPUT   ProofResults_Crossings.mat, FilledPhaseDiagram.fig
% OUTPUT  CrossingResults.fig / .png
%
% See also SUMMARIZECROSSINGS, PROVECROSSING, PLOTPROOFRESULTS.

clear;
close all;

% Stored patterns of amplitude |b| < AmpDegenerate*sqrt(alpha) count as the
% uniform state (pattern amplitudes scale like sqrt(alpha); at the verified
% points of the 2026-11 run the largest |b|/sqrt(alpha) of the pair is
% >= 0.117, at the degenerate ones <= 0.028)
AmpDegenerate = 0.05;

[T, ~] = SummarizeCrossings('ProofResults_Crossings.mat');
S = load('ProofResults_Crossings.mat', 'Points');
P = S.Points;

% keep only the boundary points of the current ProofSites.mat (a rebuild
% with a stricter curve filter can drop points a batch already ran)
L = load('ProofSites.mat', 'Sites');
Cur = CrossingPointsFromSites(L.Sites);
ptKey = @(c, i, a, m) sprintf('%d_%d_%.10f_%.10f', c, i, a, m);
curKey = arrayfun(@(q) ptKey(q.curve, q.idx, q.alpha0, q.m0), Cur, 'UniformOutput', false);
inCur = ismember(arrayfun(@(k) ptKey(T.curve(k), T.idx(k), T.alpha0(k), T.m0(k)), 1:height(T), ...
    'UniformOutput', false), curKey);
if any(~inCur)
    fprintf('%d point(s) of the batch are no longer proof sites (dropped)\n', nnz(~inCur));
end
T = T(inCur, :);
status = cellstr(T.status)';

% split 'newton failed' by whether the boundary point itself is degenerate
for k = find(strcmp(status, 'newton failed'))
    j = find([P.curve] == T.curve(k) & [P.idx] == T.idx(k), 1);
    amp = 0;
    for x = {P(j).xa, P(j).xb}
        if ~isempty(x{1}), amp = max(amp, norm(x{1}.b)); end
    end
    if amp / sqrt(T.alpha0(k)) < AmpDegenerate
        status{k} = 'newton failed (degenerate)';
    else
        status{k} = 'newton failed (other)';
    end
end

% outcome -> label, marker style
Kinds = {
    'verified',                   'verified: sign change proved',                    {'o', 'MarkerSize', 3, 'MarkerFaceColor', [0 0.6 0], 'MarkerEdgeColor', [0 0.45 0]}
    'newton failed (degenerate)', 'Newton failed: patterns near-uniform',            {'x', 'Color', [0.85 0 0], 'MarkerSize', 11, 'LineWidth', 2}
    'newton failed (other)',      'Newton failed: left the branch',                  {'s', 'Color', [0.9 0.45 0], 'MarkerSize', 8, 'LineWidth', 1.5}
    'no sign change',             'no sign change',                                  {'d', 'Color', [0.6 0 0.6], 'MarkerSize', 8, 'LineWidth', 1.5}
    'gap too small',              'gap below error bound',                           {'^', 'Color', [0 0.3 0.8], 'MarkerSize', 8, 'LineWidth', 1.5}
    'proof failed',               'proof failed',                                    {'v', 'Color', [0.5 0.2 0], 'MarkerSize', 8, 'LineWidth', 1.5}
    'error',                      'error',                                           {'*', 'Color', [0 0 0], 'MarkerSize', 8, 'LineWidth', 1.5}
    'pending',                    'still running',                                   {'o', 'MarkerSize', 6, 'Color', [0.45 0.45 0.45], 'LineWidth', 1}
    };
unknown = setdiff(unique(status), Kinds(:, 1));
for u = unknown(:)'
    Kinds(end+1, :) = {u{1}, u{1}, {'+', 'Color', [0 0 0], 'MarkerSize', 8, 'LineWidth', 1.5}}; %#ok<SAGROW>
end

f = openfig('FilledPhaseDiagram.fig', 'visible');
ax = findobj(f, 'Type', 'axes');
ax = ax(1);
set(findobj(ax, 'Type', 'surface'), 'FaceAlpha', 0.35);
set(findobj(ax, 'Type', 'patch'), 'FaceAlpha', 0.35);
set(findobj(ax, 'Type', 'line'), 'Color', [0.6 0.6 0.6]);
delete(findobj(f, 'Type', 'legend'));
bg = allchild(ax);              % faded diagram, reused for the inset
hold(ax, 'on');

m = T.m0';
a = T.alpha0';
hs = gobjects(0);
labels = {};
for i = 1:size(Kinds, 1)
    sel = strcmp(status, Kinds{i, 1});
    if ~any(sel), continue; end
    hs(end+1) = plot(ax, m(sel), a(sel), Kinds{i, 3}{:}, 'LineStyle', 'none'); %#ok<SAGROW>
    labels{end+1} = sprintf('%s (%d)', Kinds{i, 2}, nnz(sel)); %#ok<SAGROW>
end
if numel(hs) == 1
    legend(ax, hs, labels, 'Location', 'southeast');   % one entry: keep the axes full width (uniform region, no points)
else
    legend(ax, hs, labels, 'Location', 'eastoutside');
end
nV = nnz(strcmp(status, 'verified'));
nP = nnz(strcmp(status, 'pending'));
ttl = sprintf('Change of energy ordering across the phase boundaries: %d of %d verified', nV, numel(status));
if nP > 0, ttl = sprintf('%s, %d running', ttl, nP); end
title(ax, ttl, 'FontSize', 15);

% inset on a small cluster of failures
bad = ~ismember(status, {'verified', 'pending'});
if any(bad)
    mb = m(bad); ab = a(bad);
    xl = xlim(ax); yl = ylim(ax);
    span = max([range(mb) / range(xl), range(ab) / range(yl)]);
    if span < 0.05
        pad = max([range(mb), range(ab), 2e-3]);
        ix = mean(mb) + [-1 1] * 2 * pad;
        iy = max(mean(ab) + [-1 1] * 2 * pad, yl(1));
        rectangle(ax, 'Position', [ix(1), iy(1), diff(ix), diff(iy)], 'EdgeColor', 'k', 'LineWidth', 1);
        axi = axes(f, 'Position', [0.54 0.16 0.17 0.24], 'Box', 'on'); %#ok<LAXES>
        copyobj(bg, axi);
        hold(axi, 'on');
        for i = 1:size(Kinds, 1)
            sel = strcmp(status, Kinds{i, 1});
            if any(sel), plot(axi, m(sel), a(sel), Kinds{i, 3}{:}, 'LineStyle', 'none'); end
        end
        hold(axi, 'off');
        xlim(axi, ix); ylim(axi, iy);
        set(axi, 'FontSize', 9, 'Layer', 'top');
        axi.XAxis.Exponent = 0;
        axi.YAxis.Exponent = 0;
        title(axi, sprintf('zoom: \\alpha \\approx %.3f, m \\approx %.3f', mean(ab), mean(mb)), 'FontSize', 9);
    end
end
hold(ax, 'off');

savefig(f, 'CrossingResults.fig');
saveas(f, 'CrossingResults.png');
fprintf('Saved CrossingResults.fig / .png\n');
for i = 1:size(Kinds, 1)
    n = nnz(strcmp(status, Kinds{i, 1}));
    if n > 0, fprintf('  %-28s %d\n', Kinds{i, 1}, n); end
end

function Lines = PhaseBoundaryLines(Surface, AllSGForMinimality, Curves, Opts)
%PHASEBOUNDARYLINES  The black boundary lines drawn over the filled phase
%   diagrams: each CoexistenceCurves entry filtered to its genuine
%   boundary stretches (FILTERCURVETOMINIMAL.M), with every stretch's ends
%   extended along the curve's own traced path to the point where it meets
%   a neighbouring boundary -- so the lines join at TRIPLE POINTS.
%
%   WHY: near a triple point (A|B|C) the third phase's interpolated energy
%   is within round-off of the curve's own, so ISCURVEPOINTGLOBALLYMINIMAL
%   drops the last point or two of the A/B curve (and the curve is sampled
%   at steps up to 1e-2 anyway). Each of the three curves then stops short
%   and the junction is left open.
%
%   HOW: the full traced A/B curve passes through the triple point, and so
%   do the full A/C and B/C (or A/-99, ...) curves. From each stretch end,
%   walk on along the A/B curve's unfiltered points (at most Opts.MaxExt
%   in (m,alpha) arc length) and stop at the first crossing with the full
%   path of another curve that shares a phase with it (A or B). The
%   extension is accepted only if that crossing lies within Opts.JoinTol
%   of a drawn stretch of the other curve -- i.e. it really is a junction
%   of drawn lines, not a crossing out in a region the curve doesn't bound
%   (e.g. a stretch that ends because one phase's sweep has no data).
%
%   LINES   cell array, one 2 x n [m; alpha] polyline per drawn stretch.
%   OPTS    .MaxExt (0.05), .JoinTol (0.02).
%
%   See also FILTERCURVETOMINIMAL, ISCURVEPOINTGLOBALLYMINIMAL,
%   PLOTFILLEDPHASEDIAGRAM.

if nargin < 4, Opts = struct(); end
MaxExt  = getopt(Opts, 'MaxExt', 0.05);
JoinTol = getopt(Opts, 'JoinTol', 0.02);

nC = numel(Curves);
P = cell(1, nC); runs = cell(1, nC); pair = zeros(nC, 2);
for i = 1:nC
    C = Curves(i);
    pair(i, :) = [C.SG1, C.SG2];
    [Mp, ~] = FilterCurveToMinimal(Surface, AllSGForMinimality, C);
    if isempty(Mp)
        continue;
    end
    P{i} = [C.AllM(:)'; C.AllAlpha(:)'];
    v = ~isnan(Mp(:)');
    d = diff([false, v, false]);
    s = find(d == 1); e = find(d == -1) - 1;
    keep = (e - s) >= 1;                       % at least 2 points
    runs{i} = [s(keep); e(keep)];
end

% Drawn points of every curve, for the JoinTol test
drawn = cell(1, nC);
for i = 1:nC
    for r = 1:size(runs{i}, 2)
        drawn{i} = [drawn{i}, P{i}(:, runs{i}(1, r):runs{i}(2, r))];
    end
end

Lines = {};
for i = 1:nC
    nb = find(any(ismember(pair, pair(i, :)), 2))';
    nb(nb == i) = [];
    nb = nb(~cellfun('isempty', drawn(nb)));
    for r = 1:size(runs{i}, 2)
        s = runs{i}(1, r); e = runs{i}(2, r);
        L = P{i}(:, s:e);
        pre  = local_extend(P{i}, s, -1, MaxExt, P, drawn, nb, JoinTol);
        post = local_extend(P{i}, e, +1, MaxExt, P, drawn, nb, JoinTol);
        Lines{end+1} = [fliplr(pre), L, post]; %#ok<AGROW>
    end
end
end

%% ------------------------------------------------------------------------
function X = local_extend(Pi, k, dir, MaxExt, P, drawn, nb, JoinTol)
% Points to append beyond index K of curve PI (walking in direction DIR)
% up to and including the first accepted junction; empty if none.
X = zeros(2, 0);
n = size(Pi, 2);
path = Pi(:, k); len = 0; j = k;
while true
    j = j + dir;
    if j < 1 || j > n
        break;
    end
    len = len + norm(Pi(:, j) - path(:, end));
    path(:, end+1) = Pi(:, j); %#ok<AGROW>
    if len >= MaxExt
        break;
    end
end
if size(path, 2) < 2
    return;
end
best = Inf; bestPt = [];
for q = nb
    [t, pt] = local_first_crossing(path, P{q});
    if t < best && min(vecnorm(drawn{q} - pt, 2, 1)) <= JoinTol
        best = t; bestPt = pt;
    end
end
if isinf(best)
    return;
end
seg = floor(best);                 % crossing lies on path segment seg (1-based)
X = [path(:, 2:seg), bestPt];
end

%% ------------------------------------------------------------------------
function [tBest, ptBest] = local_first_crossing(A, B)
% First crossing of polyline A (2 x na) with polyline B (2 x nb), as a
% fractional segment position along A (seg + u, seg 1-based); Inf if none.
tBest = Inf; ptBest = [];
if size(B, 2) < 2
    return;
end
b0 = B(:, 1:end-1); b1 = B(:, 2:end); db = b1 - b0;
for s = 1:size(A, 2) - 1
    a0 = A(:, s); da = A(:, s+1) - a0;
    den = da(1) * db(2, :) - da(2) * db(1, :);
    w = b0 - a0;
    u = (w(1, :) .* db(2, :) - w(2, :) .* db(1, :)) ./ den;   % along A
    v = (w(1, :) * da(2)    - w(2, :) * da(1))    ./ den;     % along B
    hit = den ~= 0 & u >= 0 & u <= 1 & v >= 0 & v <= 1;
    if any(hit)
        u = min(u(hit));
        tBest = s + u;
        ptBest = a0 + u * da;
        return;
    end
end
end

function v = getopt(s, name, default)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

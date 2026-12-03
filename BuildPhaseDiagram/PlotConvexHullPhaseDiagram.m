% PlotConvexHullPhaseDiagram.m
%
% Equilibrium phase diagram from the LOWER CONVEX HULL of the true energy
% in m at each alpha (FINDCOEXISTENCEBRIDGES.M): the classic common-
% tangent construction, so a phase-separated mixture is used wherever it
% beats every single phase.
%   - single-phase (coherent) regions: coloured by SG -- the hull touches
%     that SG's own energy curve there;
%   - two-phase coexistence regions: light grey, cross-hatched (tie-lines
%     joining the two coexisting compositions (m_lo, m_hi) are horizontal
%     and are not drawn individually); where one coexisting pair hands
%     over to another between adjacent alpha slices, the two bands meet at
%     the shared edge (a black three-phase line is drawn there only if
%     DrawThreePhaseLines is true; it is off for the paper figure);
%   - binodals (m_lo(alpha), m_hi(alpha) of each pair): black;
%   - uniform (disordered) state: not coloured.
% Compare PLOTFILLEDPHASEDIAGRAM.M (pointwise minimum, no mixtures).
%
% INPUT   EnergySurface.mat (BUILDENERGYSURFACE), CoexistenceBridges.mat
%         (FINDCOEXISTENCEBRIDGES; built if missing -- force a rebuild
%         with FindCoexistenceBridges(Surface, [], true) after the
%         surface changes)
% OUTPUT  ConvexHullPhaseDiagram.fig / .png
%
% See also FINDCOEXISTENCEBRIDGES, APPLYCOEXISTENCEBRIDGES,
% BUILDPHASEDIAGRAMRASTER, PLOTFILLEDPHASEDIAGRAM.

clear;
close all;

HatchSpacing = 0.016;         % hatch spacing, as a fraction of the axes height
HatchColor   = [0.47, 0.47, 0.47];
ThreePhaseTolM  = 0.01;       % m-overlap tolerance for two bands to share a three-phase line
DrawThreePhaseLines = false;  % black line at each band handover; off for the paper figure
ShortBandSlices = 2;          % report coexistence bands at most this many alpha slices tall
NoiseBandSlices = 1;          % drop bands at most this many slices tall (hull flicker)
MaxGapSlices    = 2;          % then merge same-pair bands separated by at most this many slices

Surface = BuildEnergySurface();
Bridges = FindCoexistenceBridges(Surface);
[M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface);
nSG = numel(AllSG);
[WinnerH, cmapH, coex_code] = ApplyCoexistenceBridges(M, A, Winner, cmap, Bridges);
cmapH(coex_code, :) = [0.86, 0.86, 0.86];   % two-phase: light grey

figure('Position', [100, 100, 1200, 800]);
hold on;
colormap(cmapH);
% Two-phase bands are also drawn as polygons (below): a tangent onto the
% uniform state can end past the raster's m-grid, where there are no cells.
alphaGrid = [Surface.alpha];
bAlpha = [Bridges.alpha];
[~, bSlice] = min(abs(bAlpha(:) - alphaGrid(:)'), [], 2);
pairs = [[Bridges.SG_lo]', [Bridges.SG_hi]'];
[uPairs, ~, ic] = unique(pairs, 'rows');
bands = {};
for p = 1:size(uPairs, 1)
    idx = find(ic == p);
    [~, o] = sort(bSlice(idx)); idx = idx(o);
    sl = bSlice(idx)';
    breaks = [0, find(diff(sl) > 1), numel(idx)];
    for r = 1:numel(breaks) - 1
        bands{end+1} = idx(breaks(r)+1:breaks(r+1)); %#ok<SAGROW>
    end
end
% Single-slice bands are hull flicker between nearly degenerate phases
% (e.g. sigma reappearing for one slice inside the A15/uniform band near
% alpha = 0.69, which split that band and stacked three three-phase lines
% one slice apart). Drop them -- the raster still shades their cells grey
% -- and merge what remains of each pair across the short gaps they leave.
bandLen = @(bd) bSlice(bd(end)) - bSlice(bd(1)) + 1;
isNoise = cellfun(bandLen, bands) <= NoiseBandSlices;
for bd = bands(isNoise)
    fprintf('Dropped %d-slice coexistence band: SG %g / SG %g at alpha = %.5g\n', ...
        bandLen(bd{1}), Bridges(bd{1}(1)).SG_lo, Bridges(bd{1}(1)).SG_hi, Bridges(bd{1}(1)).alpha);
end
bands = bands(~isNoise);
bandPair = cellfun(@(bd) ic(bd(1)), bands);
merged = {};
for p = unique(bandPair(:))'
    bp = bands(bandPair == p);
    [~, o] = sort(cellfun(@(bd) bSlice(bd(1)), bp)); bp = bp(o);
    cur = bp{1};
    for q = 2:numel(bp)
        if bSlice(bp{q}(1)) - bSlice(cur(end)) - 1 <= MaxGapSlices
            cur = [cur(:); bp{q}(:)];
        else
            merged{end+1} = cur; %#ok<AGROW>
            cur = bp{q};
        end
    end
    merged{end+1} = cur; %#ok<AGROW>
end
bands = merged;
% The raster shows the POINTWISE winner, not WinnerH: every two-phase area
% is covered by an opaque band polygon below, and outside the bands the
% hull touches the pointwise-minimal phase, so the two agree there. With
% WinnerH, pcolor's flat shading (each cell coloured from its lower-left
% vertex on this row-scaled m-grid) shifted the raster's coexistence
% boundary by up to a slice against the polygons, leaving unhatched grey
% strips and sawtooth teeth along band edges. Single phases now run on
% under the polygons, which hide that offset.
WinnerPlot = Winner;
WinnerPlot(Winner == uniform_code) = NaN;    % uniform state: not coloured
% Cells CENTRED on the samples: edges at the midpoints between rows (the
% same slice edges the bands are padded to) and between columns. Plain
% pcolor(M, A, C) colours each cell from its lower-left vertex, so a row's
% colours ran up to the next sample -- e.g. a sigma notch above the
% cylinders/sigma/A15 three-phase line at alpha = 0.5523.
[nr, nc] = size(M);
Ae = [A(1, 1); (A(1:end-1, 1) + A(2:end, 1)) / 2; A(end, 1)];
Mc = [M(:, 1), (M(:, 1:end-1) + M(:, 2:end)) / 2, M(:, end)];
Me = [Mc(1, :); (Mc(1:end-1, :) + Mc(2:end, :)) / 2; Mc(end, :)];
Ce = nan(nr + 1, nc + 1);  Ce(1:nr, 1:nc) = WinnerPlot;
pcolor(Me, repmat(Ae, 1, nc + 1), Ce);
shading flat;
clim([0.5, coex_code + 0.5]);
% (after SHADING, which would reset these patches to FaceColor 'flat')
% Each band is padded to the MIDPOINT between its end slices and the
% neighbouring alpha slices of the actual grid (not by half the median
% step: the grid is not uniform -- BUILDSTARTINGBRANCHES.M adds extra save
% points near known transitions -- so a fixed half-step left white slivers
% between consecutive bands where the local spacing is wider). Two bands
% that hand over between adjacent slices then share the same edge alpha.
if ~issorted(alphaGrid)
    error('PlotConvexHullPhaseDiagram:unsortedGrid', ...
        'Surface alphas must be sorted ascending (band contiguity uses slice indices).');
end
nGrid = numel(alphaGrid);
edgeLo = @(s) (s > 1)     * (alphaGrid(max(s-1, 1)) + alphaGrid(s)) / 2 + (s == 1)     * alphaGrid(s);
edgeHi = @(s) (s < nGrid) * (alphaGrid(min(s+1, nGrid)) + alphaGrid(s)) / 2 + (s == nGrid) * alphaGrid(s);
% Handovers (see the three-phase lines below): band c takes over directly
% above band b, with overlapping end tie-lines. Only these ends are padded
% to the shared edge; an end with no partner stops at its own last slice
% (padding it pushed the binodal half a step into the neighbouring
% single-phase region, e.g. below the A15/sigma band at alpha = 0.55).
nB = numel(bands);
bS1 = cellfun(@(bd) bSlice(bd(1)), bands);  bSN = cellfun(@(bd) bSlice(bd(end)), bands);
tieLo = cell2mat(cellfun(@(bd) [Bridges(bd(1)).m_lo,   Bridges(bd(1)).m_hi],   bands(:), 'UniformOutput', false));
tieHi = cell2mat(cellfun(@(bd) [Bridges(bd(end)).m_lo, Bridges(bd(end)).m_hi], bands(:), 'UniformOutput', false));
isHandover = false(nB);                     % isHandover(b, c): c takes over above b
for b = 1:nB
    for c = 1:nB
        isHandover(b, c) = c ~= b && bS1(c) == bSN(b) + 1 && ...
            max(tieHi(b, 1), tieLo(c, 1)) <= min(tieHi(b, 2), tieLo(c, 2)) + ThreePhaseTolM;
    end
end
padHi = any(isHandover, 2)';  padLo = any(isHandover, 1);

BandInfo = struct('s1', {}, 'sN', {}, 'a', {}, 'ml', {}, 'mh', {});
bandPolys = polyshape.empty;
for b = 1:numel(bands)
    band = bands{b};
    a = [Bridges(band).alpha]; ml = [Bridges(band).m_lo]; mh = [Bridges(band).m_hi];
    s1 = bSlice(band(1));  sN = bSlice(band(end));
    % Extend the binodals to the padded edges LINEARLY from the two end
    % slices (holding m constant drew a vertical stub on every binodal
    % next to each three-phase line); a band closing to a point is not
    % allowed to cross over.
    aLo = a(1);  aHi = a(end);
    if padLo(b), aLo = edgeLo(s1); end
    if padHi(b), aHi = edgeHi(sN); end
    if numel(a) >= 2
        ext = @(v, i, j, a0) v(i) + (v(j) - v(i)) / (a(j) - a(i)) * (a0 - a(i));
        mlLo = ext(ml, 1, 2, aLo);  mhLo = ext(mh, 1, 2, aLo);
        mlHi = ext(ml, numel(a), numel(a)-1, aHi);  mhHi = ext(mh, numel(a), numel(a)-1, aHi);
        if mhLo < mlLo, mlLo = (mlLo + mhLo) / 2; mhLo = mlLo; end
        if mhHi < mlHi, mlHi = (mlHi + mhHi) / 2; mhHi = mlHi; end
    else
        mlLo = ml(1); mhLo = mh(1); mlHi = ml(1); mhHi = mh(1);
    end
    a  = [aLo, a, aHi];
    ml = [mlLo, ml, mlHi]; mh = [mhLo, mh, mhHi];
    BandInfo(b) = struct('s1', s1, 'sN', sN, 'a', a, 'ml', ml, 'mh', mh);
    patch('XData', [ml, fliplr(mh)], 'YData', [a, fliplr(a)], ...
        'FaceColor', cmapH(coex_code, :), 'EdgeColor', 'none');
    ws = warning('off', 'MATLAB:polyshape:repairedBySimplify');
    bandPolys(end+1) = polyshape([ml, fliplr(mh)], [a, fliplr(a)]); %#ok<SAGROW>
    warning(ws);
end

% Bands only a slice or two tall are drawn as computed, but listed: they
% are where stacks of three-phase lines appear, and may be hull noise
% rather than genuine structure.
for b = find(arrayfun(@(B) B.sN - B.s1 + 1, BandInfo) <= ShortBandSlices)
    band = bands{b};
    fprintf('Short coexistence band: SG %g / SG %g, %d alpha slice(s), alpha = %.5g..%.5g\n', ...
        Bridges(band(1)).SG_lo, Bridges(band(1)).SG_hi, BandInfo(b).sN - BandInfo(b).s1 + 1, ...
        Bridges(band(1)).alpha, Bridges(band(end)).alpha);
end

%% Cross-hatching of the two-phase bands, +/-45 degrees on screen
xl = [0, max([M(:); [Bridges.m_hi]'])];
yl = [0, 1];
xlim(xl); ylim(yl);
ax = gca;
oldUnits = ax.Units; ax.Units = 'pixels'; axPos = ax.Position; ax.Units = oldUnits;
sx = axPos(3) / diff(xl);  sy = axPos(4) / diff(yl);   % pixels per data unit
hatchRegion = union(bandPolys);
[bx, by] = boundingbox(hatchRegion);
px = bx * sx;  py = by * sy;                       % bounding box in pixels
step = HatchSpacing * axPos(4) * sqrt(2);          % intercept step for 45-degree lines
hx = []; hy = [];
for sgn = [1, -1]                                  % lines y_p = sgn*x_p + c
    cCorners = [py(1) - sgn*px(1), py(1) - sgn*px(2), py(2) - sgn*px(1), py(2) - sgn*px(2)];
    for c = floor(min(cCorners)/step)*step : step : max(cCorners)
        seg = [px(1), sgn*px(1) + c; px(2), sgn*px(2) + c] ./ [sx, sy];
        inside = intersect(hatchRegion, seg);
        if ~isempty(inside)
            hx = [hx; inside(:, 1); NaN]; %#ok<AGROW>
            hy = [hy; inside(:, 2); NaN]; %#ok<AGROW>
        end
    end
end
plot(hx, hy, '-', 'Color', HatchColor, 'LineWidth', 0.5);

%% Binodals, per contiguous band (over the padded alpha range, so they
%% reach the shared edge where the next band takes over)
for b = 1:numel(BandInfo)
    plot(BandInfo(b).ml, BandInfo(b).a, 'k-', 'LineWidth', 1.2);
    plot(BandInfo(b).mh, BandInfo(b).a, 'k-', 'LineWidth', 1.2);
end

%% Three-phase lines: ONE line per handover, at the shared edge alpha
% A handover is a band whose last slice is directly below another band's
% first slice, with the two end tie-lines overlapping (within
% ThreePhaseTolM) in m -- bands elsewhere on the m-axis that merely sit
% at adjacent alphas are not a three-phase line. The line spans the union
% of the two end tie-lines. Band ends with no such neighbour get no line
% (previously every band end was drawn, giving doubled lines one alpha
% step apart at every handover).
nThree = 0;
for b = find(DrawThreePhaseLines * (1:numel(BandInfo)))
    for c = 1:numel(BandInfo)
        if ~isHandover(b, c)        % same test that decided the padding above
            continue;
        end
        loB = [BandInfo(b).ml(end), BandInfo(b).mh(end)];   % top tie-line of b
        loC = [BandInfo(c).ml(1),   BandInfo(c).mh(1)];     % bottom tie-line of c
        aEdge = BandInfo(b).a(end);                          % == BandInfo(c).a(1)
        plot([min(loB(1), loC(1)), max(loB(2), loC(2))], [aEdge, aEdge], 'k-', 'LineWidth', 1.0);
        nThree = nThree + 1;
    end
end
fprintf('%d three-phase line(s) drawn.\n', nThree);

%% Legend: only what appears
legend_handles = gobjects(0);
legend_labels  = {};
for i = 1:nSG
    if ~any(WinnerH(:) == i)
        continue;
    end
    legend_handles(end+1) = patch(NaN, NaN, cmapH(i,:)); %#ok<AGROW>
    legend_labels{end+1}  = sprintf('SG %g', AllSG(i)); %#ok<AGROW>
end
legend_handles(end+1) = patch(NaN, NaN, cmapH(coex_code,:));
legend_labels{end+1}  = 'Two-phase';
legend_handles(end+1) = patch(NaN, NaN, [1 1 1], 'EdgeColor', [0 0 0]);
legend_labels{end+1}  = 'Uniform';

xlabel('m (mean)', 'FontSize', 14);
ylabel('\alpha', 'FontSize', 14);
title('Phase Diagram (lower convex hull: single-phase and coexistence regions)', 'FontSize', 15);
xlim([0, max([M(:); [Bridges.m_hi]'])]);
ylim([0, 1]);
grid on;
legend(legend_handles, legend_labels, 'Location', 'eastoutside');
hold off;

savefig('ConvexHullPhaseDiagram.fig');
saveas(gcf, 'ConvexHullPhaseDiagram.png');
fprintf('Saved ConvexHullPhaseDiagram.fig / .png (%d coexistence bridges, %d pairs)\n', ...
    numel(Bridges), size(uPairs, 1));

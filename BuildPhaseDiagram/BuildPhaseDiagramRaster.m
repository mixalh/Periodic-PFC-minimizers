function [M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface)
%BUILDPHASEDIAGRAMRASTER  Pointwise global-minimum raster over
%   BuildEnergySurface()'s own (alpha,m) grid -- the same pointwise-
%   minimum pattern FINDCOEXISTENCEBRIDGES.M/ISCURVEPOINTGLOBALLYMINIMAL.M
%   already use (E_true = E_stored + g_alpha(m), see
%   PFCUNIFORMBULKENERGY.M's header for why the stored energy alone
%   cannot be compared directly) -- factored out of
%   PLOTFILLEDPHASEDIAGRAM.M so the same raster can be reused unchanged
%   by a different coordinate system's plot (e.g.
%   PLOTFILLEDPHASEDIAGRAMLB.M's Landau-Brazovskii rescaling): the raster
%   itself never depends on which axes it's eventually drawn in.
%
%   RESOLUTION: BUILDENERGYSURFACE.M's grid is 313 alpha slices x 1000
%   m-points each (confirmed directly from EnergySurface.mat). The
%   m-grid is NOT shared across alpha slices (it scales with alpha, e.g.
%   alpha~1.8e-5 tops out at m~0.003 while alpha=1 reaches m~0.75, the
%   expected near-bifurcation narrowing), so M/A are genuine per-row-
%   varying quadrilateral meshes (what PCOLOR wants directly), not a
%   single shared m-axis.
%
%   [M, A, WINNER, ALLSG, CMAP, UNIFORM_CODE] = BUILDPHASEDIAGRAMRASTER(SURFACE)
%     M, A        - nAlpha x nM matrices (native (m,alpha) coordinates)
%     WINNER      - nAlpha x nM integer codes: WINNER(i,j) indexes into
%                   CMAP's rows -- 1..numel(ALLSG) for a real SG
%                   (ALLSG(WINNER(i,j))), or UNIFORM_CODE for the uniform
%                   (disordered) state
%     ALLSG       - every SG id found anywhere in SURFACE (does NOT
%                   include -99; pass UNIQUE([ALLSG,-99]) to
%                   ISCURVEPOINTGLOBALLYMINIMAL.M/FILTERCURVETOMINIMAL.M,
%                   which need -99 in their own comparison set)
%     CMAP        - (numel(ALLSG)+1) x 3 RGB, reusing
%                   FILLWINNINGREGIONS.M's palette for the SGs it already
%                   covers (visual continuity), fresh distinguishable
%                   colors for every other SG, and a neutral near-white
%                   for the uniform state (a real, well-defined region
%                   here, not FILLWINNINGREGIONS.M's convex-hull
%                   "uncertain" device, which doesn't exist in this
%                   pointwise approach)
%     UNIFORM_CODE - numel(ALLSG)+1, the WINNER code meaning "uniform"
%
%   See also FINDCOEXISTENCEBRIDGES, ISCURVEPOINTGLOBALLYMINIMAL,
%   FILTERCURVETOMINIMAL, BUILDENERGYSURFACE, PFCUNIFORMBULKENERGY,
%   PLOTFILLEDPHASEDIAGRAM, PLOTFILLEDPHASEDIAGRAMLB.

nAlpha = numel(Surface);
nM     = numel(Surface(1).m);

AllSG = unique([Surface.SG]);
nSG   = numel(AllSG);
uniform_code = nSG + 1;

%% Build the raster: quadrilateral mesh (M, A) and the winner code at each cell
M      = zeros(nAlpha, nM);
A      = zeros(nAlpha, nM);
Winner = zeros(nAlpha, nM);

for i = 1:nAlpha
    S = Surface(i);
    m = S.m(:)';
    if numel(m) ~= nM
        error('BuildPhaseDiagramRaster:raggedGrid', ...
            'Surface(%d) has %d m-point(s), expected %d -- BuildEnergySurface''s grid is not uniform in length; this function assumes it is.', ...
            i, numel(m), nM);
    end
    M(i, :) = m;
    A(i, :) = S.alpha;

    g = PFCUniformBulkEnergy(S.alpha, m);
    Etrue_all = [S.E + g; g];           % each SG's true energy, then the uniform row
    SG_all    = [S.SG(:); NaN];         % NaN marks the uniform row
    [~, idxmin] = min(Etrue_all, [], 1, 'omitnan');

    sg_at_m = SG_all(idxmin);
    code = zeros(1, nM);
    is_uniform = isnan(sg_at_m);
    code(is_uniform) = uniform_code;
    [tf, loc] = ismember(sg_at_m(~is_uniform), AllSG);
    assert(all(tf), 'BuildPhaseDiagramRaster:unknownSG', 'Winning SG not found in AllSG -- should not happen.');
    code(~is_uniform) = loc;
    % Once the row (increasing m) reaches the uniform state, it stays
    % uniform: an ordered SG "winning" beyond that is a branch computed
    % past where the true uniform transition already happened, never a
    % re-entrant phase (seen: a 4-cell SG -12 patch at alpha=0.971 just
    % past SG221's data end).
    first_ord = find(code ~= uniform_code, 1);
    if ~isempty(first_ord)
        first_uni = find(code(first_ord:end) == uniform_code, 1);
        if ~isempty(first_uni)
            code(first_uni + first_ord - 1:end) = uniform_code;
        end
    end
    Winner(i, :) = code;
end

%% Colors
known_colors = containers.Map('KeyType', 'double', 'ValueType', 'any');
known_colors(0)    = [0.0, 0.4, 0.8];   % Blue
known_colors(70)   = [0.8, 0.0, 0.0];   % Red
known_colors(230)  = [0.0, 0.6, 0.0];   % Green
known_colors(-17)  = [0.8, 0.4, 0.0];   % Orange
known_colors(229)  = [0.6, 0.0, 0.8];   % Purple
known_colors(225)  = [0.0, 0.6, 0.6];   % Cyan
known_colors(136)  = [0.85, 0.1, 0.55]; % Magenta/pink
known_colors(223)  = [0.55, 0.45, 0.0]; % Olive
known_colors(221)  = [0.45, 0.25, 0.05]; % Brown

cmap = zeros(nSG + 1, 3);
fallback_palette = lines(max(nSG, 1));
nFallback = 0;
for i = 1:nSG
    sg = AllSG(i);
    if isKey(known_colors, sg)
        cmap(i, :) = known_colors(sg);
    else
        nFallback = nFallback + 1;
        cmap(i, :) = fallback_palette(mod(nFallback-1, size(fallback_palette,1)) + 1, :);
    end
end
cmap(uniform_code, :) = [0.93, 0.93, 0.93];   % near-white: uniform (disordered) state

end

function Bridges = FindCoexistenceBridges(Surface, cache_file, force_rebuild)
%FINDCOEXISTENCEBRIDGES  Finds, at every alpha already sampled by
%   BUILDENERGYSURFACE.M (the existing MBranch_alpha_*.mat grid -- dense
%   enough as-is, no extra densification done here), every point where a
%   two-phase (different-SG) common-tangent/Maxwell construction beats
%   every single computed branch: the LOWER convex hull of the TRUE
%   energy, restricted to edges whose two endpoints come from DIFFERENT
%   SGs (a same-SG hull edge is just that phase's own locally convex
%   section, not a coexistence signal; folded/non-convex single-SG
%   regions, e.g. SG 136/223, are intentionally NOT reported here, per
%   instruction).
%
%   E_true is reconstructed from the stored (already-normalized)
%   MBranch(i).E via E_true = E_stored + g_alpha(m) -- see
%   PFCUNIFORMBULKENERGY.M's header for exactly why this matters (the
%   hull/tangent construction is not invariant under the nonlinear
%   g_alpha(m) that DETERMINEE.M subtracts, unlike the same-m crossings
%   TRACECOEXISTENCECURVE.M/TRACEREALVSUNIFORMCURVE.M already find, which
%   are unaffected since g_alpha(m) cancels at equal m).
%
%   Every SG (and the uniform state) at a given alpha shares the EXACT
%   SAME m-grid (MBranch(1).m, just NaN-padded past wherever a branch
%   stopped early -- see BUILDENERGYSURFACE.M), so at any one grid-m there
%   can be several competing SG samples stacked at that identical m. A
%   higher-energy one is always strictly dominated there and can never be
%   a lower-hull vertex regardless of what happens at other m -- so
%   rather than hand a generic hull routine a point cloud with many
%   exactly-tied x-values (which degenerates: see this file's own
%   development notes), this first collapses each m down to its
%   POINTWISE minimum across every SG/uniform candidate (keeping track of
%   which one won), THEN takes the lower hull of that single-valued
%   result -- exact (discarding a dominated same-m point never changes a
%   lower hull) and far cheaper (hull size = grid size, not grid*nSG).
%
%   Each hull bridge edge marks a genuine coexistence PLATEAU: the
%   overall mean jumps from M_LO to M_HI across it (a phase-separated
%   mixture of SG_LO and SG_HI), rather than a single crossing point --
%   this is generally NOT the same m as the corresponding same-m
%   equi-energy curve, except where the plateau width happens to shrink
%   to zero.
%
%   SURFACE (optional): BUILDENERGYSURFACE.M's output; built/loaded with
%   its own defaults if omitted.
%   CACHE_FILE (default 'CoexistenceBridges.mat'): cached for convenience/
%   consistency with BUILDENERGYSURFACE.M's own pattern.
%   FORCE_REBUILD (default false): ignore any existing cache.
%
%   OUTPUT  Bridges(k): .alpha, .SG_lo, .SG_hi, .m_lo, .m_hi (m_lo<m_hi),
%           .E_lo, .E_hi (STORED/normalized energy -- i.e. the ordinary
%           MBranch(i).E convention, NOT E_true -- at the two touch
%           points, for plotting alongside the existing curves).
%
%   See also PFCUNIFORMBULKENERGY, BUILDENERGYSURFACE,
%   FINDPAIRCROSSINGATALPHA, PLOTEQUIENERGYVSINTERSECTIONS.

if nargin < 1 || isempty(Surface)
    Surface = BuildEnergySurface();
end
if nargin < 2 || isempty(cache_file)
    cache_file = 'CoexistenceBridges.mat';
end
if nargin < 3 || isempty(force_rebuild)
    force_rebuild = false;
end

if ~force_rebuild && exist(cache_file, 'file')
    d = load(cache_file, 'Bridges');
    if isfield(d, 'Bridges')
        Bridges = d.Bridges;
        fprintf('Loaded cached coexistence bridges from %s (%d bridge(s)).\n', ...
            cache_file, numel(Bridges));
        return;
    end
end

UniformExtendM = 0.5;   % how far past each slice's grid end the uniform state is sampled

Bridges = struct('alpha', {}, 'SG_lo', {}, 'SG_hi', {}, ...
    'm_lo', {}, 'm_hi', {}, 'E_lo', {}, 'E_hi', {});

fprintf('Scanning %d alpha slice(s) for cross-SG coexistence bridges...\n', numel(Surface));
for k = 1:numel(Surface)
    S = Surface(k);
    alpha = S.alpha;
    m = S.m(:)';
    g = PFCUniformBulkEnergy(alpha, m);

    % Candidates: every SG's own true energy, plus the uniform state's
    % bulk curve (true energy g(m); stored energy identically 0).
    Etrue_all   = [S.E + g; g];
    Estored_all = [S.E;     zeros(1, numel(m))];
    SG_all = [S.SG(:); -99];

    % The uniform state exists at EVERY m, not just on this slice's grid:
    % extend it (alone) past the grid end so a tangent onto it is not
    % clamped to the last grid point. Without this, every alpha >= ~0.5
    % had its uniform-side coexistence point stuck at max(S.m).
    dm   = median(diff(m));
    mext = m(end) + dm * (1:ceil(UniformExtendM / dm));
    m    = [m, mext];
    gext = PFCUniformBulkEnergy(alpha, mext);
    Etrue_all   = [Etrue_all,   [NaN(numel(S.SG), numel(mext)); gext]]; %#ok<AGROW>
    Estored_all = [Estored_all, [NaN(numel(S.SG), numel(mext)); zeros(1, numel(mext))]]; %#ok<AGROW>

    % Collapse to the pointwise minimum across candidates at each m (see
    % header note -- exact for a lower hull, since a same-m dominated
    % point can never be a vertex of it).
    [Emin, idxmin] = min(Etrue_all, [], 1, 'omitnan');
    valid = isfinite(Emin);
    if nnz(valid) < 2
        continue;
    end
    m_v    = m(valid);
    Emin_v = Emin(valid);
    SG_v   = SG_all(idxmin(valid));
    lin_idx = sub2ind(size(Estored_all), idxmin(valid), find(valid));
    Estored_v = Estored_all(lin_idx);

    hull_idx = local_lower_hull(m_v, Emin_v);

    for h = 1:numel(hull_idx)-1
        i1 = hull_idx(h);
        i2 = hull_idx(h+1);
        if SG_v(i1) == SG_v(i2)
            continue;  % same-SG edge -- that phase's own convex section
        end
        Bridges(end+1) = struct( ...                               %#ok<AGROW>
            'alpha', alpha, ...
            'SG_lo', SG_v(i1), 'SG_hi', SG_v(i2), ...
            'm_lo',  m_v(i1),  'm_hi',  m_v(i2), ...
            'E_lo',  Estored_v(i1), 'E_hi', Estored_v(i2));
    end
end

fprintf('Found %d cross-SG coexistence bridge(s) across %d alpha slice(s).\n', ...
    numel(Bridges), numel(Surface));

save(cache_file, 'Bridges', '-v7.3');
fprintf('Saved coexistence bridges to %s.\n', cache_file);

end

%% ========================================================================
function hull_idx = local_lower_hull(x, y)
%LOCAL_LOWER_HULL  Indices (into the ORIGINAL x/y arrays) of the lower
%   convex hull, left to right, via Andrew's monotone chain restricted to
%   the lower half -- O(n log n). Callers here guarantee unique x (see
%   header note), but ties are still broken by ascending y for
%   robustness.
tol = 1e-12 * max(1, max(abs(y)));

n = numel(x);
[~, order] = sortrows([x(:), y(:)], [1, 2]);

stack = zeros(n, 1);
k = 0;
for ii = 1:n
    p = order(ii);
    while k >= 2
        o1 = stack(k-1); o2 = stack(k);
        cr = (x(o2)-x(o1))*(y(p)-y(o1)) - (y(o2)-y(o1))*(x(p)-x(o1));
        if cr <= tol
            k = k - 1;
        else
            break;
        end
    end
    k = k + 1;
    stack(k) = p;
end

hull_idx = stack(1:k);
end

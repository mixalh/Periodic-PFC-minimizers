function Result = FindPairCrossingAtAlpha(MBranch, PlotData, SG1, SG2, target)
%FINDPAIRCROSSINGATALPHA  Finds where the OWN energies of SG1 and SG2
%   cross, at the single alpha this MBranch/PlotData belongs to -- i.e. a
%   genuine root of Ea(m)=Eb(m) for this SPECIFIC pair, regardless of
%   whether some third, unrelated phase beats both of them in between.
%
%   This is deliberately NOT what FIND_ALL_MINIMUM_CROSSINGS.M computes --
%   that only reports transitions in the CURRENT dominant-SG envelope, so
%   it can never report a pair that isn't adjacent there. BUILDEQUIENERGYCURVES.M
%   needs every requested pair's Ea=Eb curve traced in alpha regardless of
%   whether it happens to be the minimal pair at the starting alpha;
%   dominance is sorted out later, once the curves are all built.
%
%   Each SG's own (m,E) curve is taken from MBranch(i).E evaluated on the
%   SHARED comparison grid MBranch(1).m -- the SAME representation
%   FIND_ALL_MINIMUM_CROSSINGS.M's own envelope detection already relies
%   on (and which is known clean there). A branch that stopped early (e.g.
%   one of the UnusualSpheres phases) has a shorter MBranch(i).E -- but
%   it's a PREFIX of the shared grid (continuation starts at small m and
%   may simply stop partway up), so it's truncated to the overlap here
%   rather than discarded.
%
%   Deliberately NOT PlotData(i).Allm/AllE (an earlier version of this
%   file used that instead): that is each SG's own raw per-step adaptive-
%   arclength trajectory, sampled at DIFFERENT, irregular m-points for
%   every SG. Comparing two SGs that way means linearly interpolating each
%   one's piecewise-linear curve onto the OTHER's distinct sample points --
%   and wherever the two energies run close together over a stretch, every
%   single knot of either curve can flip the sign of the interpolated
%   difference, producing hundreds of fake "crossings" that aren't in the
%   true underlying smooth curves at all (confirmed: real data showed
%   batches of near-duplicate m_star values a few 1e-5 apart, the
%   signature of exactly this artifact, across m-ranges nowhere near the
%   trivial state, so MIN_MEANINGFUL_ENERGY alone couldn't catch it).
%   Sharing one grid for both SGs needs no cross-grid interpolation at
%   all, which removes the artifact outright.
%
%   SG1 or SG2 (not both) may be -99 (the uniform state, E==0 identically,
%   with no m-range restriction of its own -- only the real SG's own
%   domain matters then).
%
%   For two real SGs, a candidate crossing is discarded unless both
%   energies actually dip MEANINGFULLY below zero there (the same
%   min_meaningful_energy law FIND_ALL_MINIMUM_CROSSINGS.M itself applies,
%   duplicated locally as DEFAULT_MIN_MEANINGFUL_ENERGY) -- without this,
%   a long stretch where one or both branches have collapsed toward (or
%   sit near) the trivial E~0 state reports hundreds of sign flips from
%   ordinary Newton/floating-point noise there, none of which are visible
%   on a normal-scale plot of the two curves (the real dynamic range is
%   orders of magnitude bigger than the noise). The uniform state itself
%   needs no such check -- E==0 there is exact, not noise.
%
%   If SG1/SG2's own energies cross more than once over the m-range
%   they're both computed on, TARGET picks which one:
%     - a numeric scalar: the crossing whose m_star is nearest TARGET
%       (the approximate m BuildEquiEnergyCurves.m's hand-picked list
%       gives for this pair)
%     - 'max' / 'maximal': the crossing with the LARGEST m_star
%     - omitted/empty: legacy fallback, the SMALLEST-m crossing
%   Every candidate's m_star is printed whenever there's more than one, so
%   a bad pick can be caught by hand.
%
%   OUTPUT  Result - same field layout as one entry of
%           FIND_ALL_MINIMUM_CROSSINGS.M's Results (alpha, SG_A, SG_B,
%           m_star, m_left, m_right, solA_left, solA_right, solB_left,
%           solB_right) -- so it plugs directly into
%           BUILDEQUIENERGYCURVES.M's LOCAL_BUILD_TYPE_ENTY/
%           LOCAL_BUILD_UNIFORM_SEED -- or [] if the two SGs' own energies
%           never cross anywhere they're both computed at this alpha.
%
%   See also FIND_ALL_MINIMUM_CROSSINGS, BUILDEQUIENERGYCURVES.

if nargin < 5
    target = [];
end

alpha_val = MBranch(1).branch(1).parameters.problem.alpha;

if SG1 == -99 && SG2 == -99
    error('FindPairCrossingAtAlpha:bothUniform', 'SG1 and SG2 cannot both be the uniform state.');
end

mgrid_full = MBranch(1).m(:)';

if SG1 == -99
    i1 = [];
else
    i1 = local_find_sg(MBranch, SG1);
    if isempty(i1)
        warning('FindPairCrossingAtAlpha:noSuchSG', 'SG %d not found in MBranch at alpha=%.6g.', SG1, alpha_val);
        Result = [];
        return;
    end
end

if SG2 == -99
    i2 = [];
else
    i2 = local_find_sg(MBranch, SG2);
    if isempty(i2)
        warning('FindPairCrossingAtAlpha:noSuchSG', 'SG %d not found in MBranch at alpha=%.6g.', SG2, alpha_val);
        Result = [];
        return;
    end
end

%% Both SGs' energies live on the SAME shared grid (MBranch(1).m), just
%  possibly truncated at different lengths -- so the "overlap" is simply
%  the shorter of the two, no interpolation needed.
if isempty(i1)
    n2 = numel(MBranch(i2).E);
    n = n2;
elseif isempty(i2)
    n1 = numel(MBranch(i1).E);
    n = n1;
else
    n1 = numel(MBranch(i1).E);
    n2 = numel(MBranch(i2).E);
    n = min(n1, n2);
end
n = min(n, numel(mgrid_full));
if n < 2
    warning('FindPairCrossingAtAlpha:noOverlap', ...
        'SG(%d,%d): no overlapping m-range at alpha=%.6g.', SG1, SG2, alpha_val);
    Result = [];
    return;
end
mquery = mgrid_full(1:n);

if isempty(i1)
    E1q = zeros(1, n);
else
    E1full = MBranch(i1).E(:)';
    E1q = E1full(1:n);
end
if isempty(i2)
    E2q = zeros(1, n);
else
    E2full = MBranch(i2).E(:)';
    E2q = E2full(1:n);
end

d = E1q - E2q;
valid = isfinite(d);
cross_idx = find(valid(1:end-1) & valid(2:end) & ...
    (sign(d(1:end-1)) ~= sign(d(2:end))) & (d(1:end-1) ~= 0));
if isempty(cross_idx)
    warning('FindPairCrossingAtAlpha:noCrossing', ...
        'SG(%d,%d): own energies never cross at alpha=%.6g -- try a different anchor alpha.', ...
        SG1, SG2, alpha_val);
    Result = [];
    return;
end
%% Interpolate every candidate crossing's own m_star, then discard the
%  ones that are just noise (see the min_meaningful_energy note above).
cand_m_star = zeros(1, numel(cross_idx));
for k = 1:numel(cross_idx)
    j1 = cross_idx(k); j2 = j1 + 1;
    mm1 = mquery(j1); mm2 = mquery(j2); dd1 = d(j1); dd2 = d(j2);
    ms = mm1 - dd1 * (mm2 - mm1) / (dd2 - dd1);
    cand_m_star(k) = min(max(ms, min(mm1, mm2)), max(mm1, mm2));
end

n_raw = numel(cross_idx);
if ~isempty(i1) && ~isempty(i2)
    keep = true(1, n_raw);
    for k = 1:n_raw
        j1 = cross_idx(k); j2 = j1 + 1;
        Evals = [E1q(j1), E1q(j2), E2q(j1), E2q(j2)];
        thresh = default_min_meaningful_energy(alpha_val, cand_m_star(k));
        if max(Evals) >= 0 && min(Evals) >= thresh
            keep(k) = false;
        end
    end
    cross_idx = cross_idx(keep);
    cand_m_star = cand_m_star(keep);
    if isempty(cross_idx)
        warning('FindPairCrossingAtAlpha:noCrossing', ...
            ['SG(%d,%d): %d sign change(s) found at alpha=%.6g, but none dip meaningfully ' ...
             'below zero -- all noise near the trivial state.'], SG1, SG2, n_raw, alpha_val);
        Result = [];
        return;
    end
end

if numel(cross_idx) > 1 || numel(cross_idx) < n_raw
    fprintf('  SG(%d,%d): %d meaningful crossing(s) (of %d raw sign change(s)) at m = %s.\n', ...
        SG1, SG2, numel(cross_idx), n_raw, mat2str(cand_m_star, 5));
end

if ischar(target) || (isstring(target) && isscalar(target))
    if strcmpi(target, 'max') || strcmpi(target, 'maximal')
        [~, k_pick] = max(cand_m_star);
    else
        error('FindPairCrossingAtAlpha:badTarget', 'Unknown TARGET string "%s" (use ''max'').', char(target));
    end
elseif isempty(target)
    [~, k_pick] = min(cand_m_star);   % legacy fallback
else
    [~, k_pick] = min(abs(cand_m_star - target));
end

idx1 = cross_idx(k_pick);
idx2 = idx1 + 1;
m_star = cand_m_star(k_pick);

m1 = mquery(idx1); m2 = mquery(idx2);

s1 = (E1q(idx2) - E1q(idx1)) / (m2 - m1);
E_star = E1q(idx1) + s1 * (m_star - m1);

dm = mean(abs(diff(mquery)));
m_left = m_star - dm/2;
m_right = m_star + dm/2;

if isempty(i1)
    sol1_left = []; sol1_right = [];
else
    [sol1_left, sol1_right] = local_resolve_solution(i1, m_star, E_star, m_left, m_right, MBranch, PlotData);
end
if isempty(i2)
    sol2_left = []; sol2_right = [];
else
    [sol2_left, sol2_right] = local_resolve_solution(i2, m_star, E_star, m_left, m_right, MBranch, PlotData);
end

Result = struct('alpha', alpha_val, 'SG_A', SG1, 'SG_B', SG2, 'm_star', m_star, ...
    'm_left', m_left, 'm_right', m_right, ...
    'solA_left', sol1_left, 'solA_right', sol1_right, ...
    'solB_left', sol2_left, 'solB_right', sol2_right);
end

%% ========================================================================
function thresh = default_min_meaningful_energy(a, m)
% Same law as FIND_ALL_MINIMUM_CROSSINGS.M's own (private)
% DEFAULT_MIN_MEANINGFUL_ENERGY, duplicated here rather than exported from
% that file -- see its header for the full derivation/tuning history.
% Base quadratic-in-alpha scaling everywhere, capped at -5e-5; overridden
% to the stricter, original -1e-4 specifically where alpha > 0.8 AND
% m > 0.6 (the crowded 221/225/229/-17 corner).
base = -min(5e-5, max(1e-3 * a.^2, 1e-13));
thresh = base + 0*m;
if a > 0.8 && m > 0.6
    thresh = -1e-4;
end
end

%% ========================================================================
function idx = local_find_sg(MBranch, SG)
SGlist = [MBranch.SG];
idx = find(SGlist == SG, 1);
end

%% ========================================================================
function [sol_left, sol_right] = local_resolve_solution(i, m_star, E_star, m_left, m_right, MBranch, PlotData) %#ok<INUSD>
% Returns the branch sample nearest (m_star,E_star) AS-IS -- no
% re-solving at a perturbed mean. An earlier version of this file
% re-solved at m_left/m_right via COMPUTEZERO (mirroring
% FIND_ALL_MINIMUM_CROSSINGS.M's own bracketing convention, needed there
% for its dominant-sequence bookkeeping, which this file has no use for),
% but that one-off solve can itself fail to converge for a delicate phase
% (confirmed: SG 136/sigma, known to fold -- see the UnusualSpheres/
% toolkit's own history -- handed back a non-solution that made the
% subsequent landing Newton diverge with a residual of 1e14). The nearest
% REAL, already-solved branch sample is always trustworthy; the caller's
% own landing step (a full joint Newton+arclength solve that pins m
% exactly to m_star) is the right tool to pull it the rest of the way, and
% is far more robust than a bespoke single-point solve here.
if i <= length(PlotData) && ~isempty(PlotData(i).Allm) && ~isempty(PlotData(i).AllE)
    Allm = PlotData(i).Allm;
    AllE = PlotData(i).AllE;
else
    Allm = [MBranch(i).branch.m];
    AllE = [MBranch(i).branch.E];
end

scale_m = max(abs(m_star), 1e-8);
scale_E = max(max(abs(AllE)), 1e-8);
dm2 = 0.1 * ((Allm - m_star)/scale_m).^2;
dE2 = ((AllE - E_star)/scale_E).^2;
[~, sol_idx] = min(dm2 + dE2);

sol_left.x = MBranch(i).branch(sol_idx).x;
sol_left.parameters = MBranch(i).branch(sol_idx).parameters;
sol_left.mean = sol_left.parameters.problem.mean;
sol_left.E = determineE(sol_left.x, sol_left.parameters);

sol_right = sol_left;
end

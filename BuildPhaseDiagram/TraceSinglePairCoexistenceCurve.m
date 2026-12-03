function C = TraceSinglePairCoexistenceCurve(SG1, SG2, AnchorAlpha, ApproxM, TraceOptions, alpha_bound, Opts)
%TRACESINGLEPAIRCOEXISTENCECURVE  Trace ONE (SG1,SG2) equi-energy curve,
%   standalone -- exactly BUILDEQUIENERGYCURVES.M's own LOCAL_TRACE_PAIR
%   (plus its small helpers), extracted so a single curve can be refreshed
%   without running the whole ~50 min, ~15-curve suite there.
%
%   WHY THIS EXISTS: FillSphereBranchFromCoexistenceCurve.m needs exactly
%   one curve (SG 136 vs its neighbor) to patch SG136's own starting-branch
%   gap -- but that gap-fix runs in REBUILD.M as step 3, well BEFORE step 9
%   (BuildEquiEnergyCurves) would normally produce a fresh CoexistenceCurves.mat.
%   Without this, the gap-fix would have to reuse a STALE curve (computed
%   before whatever changed upstream, e.g. adding SG194/HCP) -- or Rebuild.m
%   would need to run twice (once to get a fresh CoexistenceCurves.mat out
%   of step 9, then redo steps 2-6 using it). Tracing just the one needed
%   pair, fresh, right where the gap-fix needs it, removes that altogether.
%
%   NOTE: Curve136_229 (SG136 vs SG229) is unaffected by whether SG194/HCP
%   exists at all -- it's purely where SG136 and SG229's OWN energies cross
%   each other. So this does NOT need step 6 (BuildMBranchesByAlpha_PSAC)
%   to have (re)run first: it PREFERS reusing whatever MBranch_alpha_*.mat
%   is already nearest ANCHORALPHA on disk (including an old "_pre-spheres"
%   backup, via PARSEMBRANCHALPHAS.M/FINDMBRANCHFILES.M), since that's
%   cheap when it's there -- but falls back to BUILDONEALPHAMBRANCHPAIR.M
%   (a from-scratch, in-memory one-alpha sweep for just SG1/SG2, needing
%   nothing but AlphaStart.mat/AlphaStart_Spheres_arclength.mat) whenever
%   no MBranch file exists at all, the nearest one is too far from
%   ANCHORALPHA (Opts.FallbackTol), or it's missing SG1 or SG2 outright.
%   This is what makes a genuinely clean build (nothing computed yet but
%   near-bifurcation starting points + the Wyckoff sphere seeds) work too,
%   not just a rebuild with years of prior MBranch files lying around.
%
%   C = TRACESINGLEPAIRCOEXISTENCECURVE(SG1, SG2, ANCHORALPHA, APPROXM,
%   TRACEOPTIONS, ALPHA_BOUND, OPTS) finds the (SG1,SG2) crossing nearest
%   APPROXM at the alpha closest to ANCHORALPHA (via
%   FINDPAIRCROSSINGATALPHA.M), then walks it with TRACECOEXISTENCECURVE.M
%   (two real SGs) or TRACEREALVSUNIFORMCURVE.M (either SG == -99, the
%   uniform state). ALPHA_BOUND may be omitted/empty, in which case it's
%   derived from AlphaStart.mat's own master alpha grid (same as
%   BuildEquiEnergyCurves.m does at its own top) -- a cheap load, not a
%   dependency on step 6. OPTS (optional): FallbackTol (default 0.02 -- a
%   nearest-on-disk MBranch farther than this from ANCHORALPHA is treated
%   as not usable), BuildOpts (passed straight through to
%   BUILDONEALPHAMBRANCHPAIR.M when the fallback fires).
%
%   Returns the same struct layout as one entry of BuildEquiEnergyCurves.m's
%   CoexistenceCurves (SG1, SG2, LandOK, AllAlpha, AllM, AllE, AllXa, AllXb,
%   ParamsTemplateA, ParamsTemplateB, haltDown, haltUp, IsFixedEnergy), or
%   [] if the pair never crosses at ANCHORALPHA at all.
%
%   See also BUILDEQUIENERGYCURVES, BUILDONEALPHAMBRANCHPAIR,
%   FINDPAIRCROSSINGATALPHA, TRACECOEXISTENCECURVE,
%   TRACEREALVSUNIFORMCURVE, FILLSPHEREBRANCHFROMCOEXISTENCECURVE.

if nargin < 7 || isempty(Opts), Opts = struct(); end
FallbackTol = local_vpopt(Opts, 'FallbackTol', 0.02);
BuildOpts   = local_vpopt(Opts, 'BuildOpts', struct());

if nargin < 6 || isempty(alpha_bound)
    if ~exist('AlphaStart.mat', 'file')
        error('TraceSinglePairCoexistenceCurve:noAlphaStart', 'AlphaStart.mat not found (needed to derive alpha_bound).');
    end
    AS = load('AlphaStart.mat', 'AlphaBranch');
    n_alpha = length(AS.AlphaBranch(1).branch);
    alpha_targets = zeros(n_alpha, 1);
    for i = 1:n_alpha
        alpha_targets(i) = AS.AlphaBranch(1).branch(i).parameters.problem.alpha;
    end
    alpha_bound = [min(alpha_targets), max(alpha_targets)];
end

[MBranch, PlotData, alpha_actual, usable] = local_try_load_from_disk(AnchorAlpha, SG1, SG2, FallbackTol);
if usable
    fprintf('TraceSinglePairCoexistenceCurve: loaded MBranch near alpha=%.6g (requested %.6g) for SG(%d,%d).\n', ...
        alpha_actual, AnchorAlpha, SG1, SG2);
else
    fprintf('TraceSinglePairCoexistenceCurve: no usable MBranch_alpha_*.mat on disk near alpha=%.6g for SG(%d,%d) -- building one from scratch.\n', ...
        AnchorAlpha, SG1, SG2);
    [MBranch, PlotData, alpha_actual] = BuildOneAlphaMBranchPair(SG1, SG2, AnchorAlpha, BuildOpts);
end

C = local_trace_pair(MBranch, PlotData, SG1, SG2, ApproxM, TraceOptions, alpha_bound);
end

%% ========================================================================
function [MBranch, PlotData, alpha_actual, usable] = local_try_load_from_disk(AnchorAlpha, SG1, SG2, FallbackTol)
MBranch = []; PlotData = []; alpha_actual = NaN; usable = false;
try
    [MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(AnchorAlpha);
catch
    return;
end
if abs(alpha_actual - AnchorAlpha) > FallbackTol
    return;
end
% SG -99 (uniform state, E == 0) is never stored in an MBranch file --
% FINDPAIRCROSSINGATALPHA.M handles it itself -- so only real SGs must be
% present.
if (SG1 ~= -99 && ~any([MBranch.SG] == SG1)) || (SG2 ~= -99 && ~any([MBranch.SG] == SG2))
    return;
end
usable = true;
end

%% ========================================================================
function v = local_vpopt(s, field, default)
if isfield(s, field) && ~isempty(s.(field)); v = s.(field); else; v = default; end
end

%% ========================================================================
function C = local_trace_pair(MBranch, PlotData, SG1, SG2, target, TraceOptions, alpha_bound)
r = FindPairCrossingAtAlpha(MBranch, PlotData, SG1, SG2, target);
if isempty(r)
    C = [];
    return;
end

if SG1 == -99 || SG2 == -99
    seed = local_build_uniform_seed(r);
    if isempty(seed)
        fprintf('  SG(%d,uniform): no usable warm-start solution -- skipped.\n', max(SG1, SG2));
        C = [];
        return;
    end
    C = TraceRealVsUniformCurve(seed, alpha_bound, TraceOptions);
else
    type_entry = local_build_type_entry(r, abs(SG1)*100000 + abs(SG2));
    if isempty(type_entry)
        fprintf('  SG(%d,%d): no usable warm-start solution -- skipped.\n', SG1, SG2);
        C = [];
        return;
    end
    C = TraceCoexistenceCurve(type_entry, alpha_bound, TraceOptions);
end

C = local_extend_to_origin(C, alpha_bound);
if ~isempty(C)
    C.IsFixedEnergy = false;
end
end

%% ========================================================================
function C = local_extend_to_origin(C, alpha_bound)
if isempty(C) || ~C.LandOK || isempty(C.AllAlpha)
    return;
end
if C.haltDown ~= 0
    return;
end
tol = 10 * alpha_bound(1);
if C.AllAlpha(1) > tol
    return;
end
C.AllAlpha = [0, C.AllAlpha];
C.AllM     = [0, C.AllM];
C.AllE     = [0, C.AllE];
C.AllXa    = [C.AllXa(1), C.AllXa];
if ~isempty(C.AllXb)
    C.AllXb = [C.AllXb(1), C.AllXb];
end
end

%% ========================================================================
function [MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(target_alpha)
[mbranch_root, names, alphas] = ParseMBranchAlphas();
[~, idx] = min(abs(alphas - target_alpha));

fname = fullfile(mbranch_root, names{idx});
data = load(fname, 'MBranch', 'PlotData');
MBranch = data.MBranch;
PlotData = data.PlotData;
alpha_actual = MBranch(1).branch(1).parameters.problem.alpha;
end

%% ========================================================================
function type_entry = local_build_type_entry(r, type_id)
if r.SG_A < r.SG_B
    SG1 = r.SG_A; SG2 = r.SG_B;
    sol1 = local_pick_sol(r.solA_right, r.solA_left);
    sol2 = local_pick_sol(r.solB_right, r.solB_left);
else
    SG1 = r.SG_B; SG2 = r.SG_A;
    sol1 = local_pick_sol(r.solB_right, r.solB_left);
    sol2 = local_pick_sol(r.solA_right, r.solA_left);
end

if isempty(sol1) || isempty(sol2)
    type_entry = [];
    return;
end

point = struct('alpha', r.alpha, 'SG1', SG1, 'SG2', SG2, 'm_star', r.m_star, ...
    'sol1', sol1, 'sol2', sol2);
type_entry = struct('SG1', SG1, 'SG2', SG2, 'type_id', type_id, 'points', point);
end

%% ========================================================================
function seed = local_build_uniform_seed(r)
if r.SG_A == -99
    SG_real = r.SG_B;
    sol = local_pick_sol(r.solB_right, r.solB_left);
else
    SG_real = r.SG_A;
    sol = local_pick_sol(r.solA_right, r.solA_left);
end

if isempty(sol)
    seed = [];
    return;
end

seed = struct('SG', SG_real, 'alpha', r.alpha, 'm_star', r.m_star, 'sol', sol);
end

%% ========================================================================
function sol = local_pick_sol(sol_right, sol_left)
if ~isempty(sol_right) && isfield(sol_right, 'x') && ~isempty(sol_right.x)
    sol = sol_right;
elseif ~isempty(sol_left) && isfield(sol_left, 'x') && ~isempty(sol_left.x)
    sol = sol_left;
else
    sol = [];
end
end

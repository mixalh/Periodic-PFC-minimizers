% BuildEquiEnergyCurves.m
%
% Builds phase-coexistence ("equi-energy", Ea=Eb) curves by DIRECT
% continuation of Fa=0/Fb=0/Ea=Eb (NSolve_Cont_Coexistence.m) and, for
% uniform-state boundaries, the one-phase Fa=0/Ea=0 reduction
% (NSolve_Cont_RealVsUniform.m).
%
% Each curve is specified explicitly by hand as (alpha, SG1, SG2, approx
% m) -- an earlier version searched for every crossing of a pair over a
% whole anchor's m-range, which turned out to have far too many spurious
% crossings at alpha=1 to pick among automatically. Now each pair also
% names the alpha it's seeded at (so a pair whose real crossing only
% exists away from alpha=1 isn't forced through that anchor) and the
% approximate m of the crossing itself: FINDPAIRCROSSINGATALPHA.M then
% just has to pick whichever of (possibly several) candidate crossings is
% NEAREST that approximate m, or -- for the two "maximal m" pairs
% (221/-99, 225/-99) -- the LARGEST one.
%
% Each curve gets its OWN named variable (Curve<SG1>_<SG2>; a leading '-'
% is spelled "m" since MATLAB identifiers can't start with a digit or
% contain '-', so SG -17 -> "m17" and the uniform state (-99) -> "m99",
% written last). That makes it possible to pare the final figure down by
% direct inspection: comment out one curve's trace line AND its entry in
% the CoexistenceCurves collection list below, then rerun -- nothing else
% is affected. There is no automatic minimality/dominance classifier here
% (an earlier version had one -- ClassifyCurveMinimality.m -- but it
% marked curves minimal that never actually were, anywhere, so it was
% removed rather than fixed).
%
% The alpha=1 pairs are traced in DECREASING alpha only (alpha=1 is the
% top of the master grid, so there's nothing above it to continue into);
% every other anchor's pairs are traced in BOTH directions.
%
% If a curve's downward walk runs cleanly off the bottom of the master
% alpha grid (HALTDOWN==0 -- a genuine boundary exit, not a Newton/
% collapse failure) rather than stopping for some other reason, the
% idealized bifurcation point (m,alpha)=(0,0) is appended to it (see
% LOCAL_EXTEND_TO_ORIGIN).
%
% See also FINDPAIRCROSSINGATALPHA, TRACECOEXISTENCECURVE,
% TRACEREALVSUNIFORMCURVE, NSOLVE_CONT_COEXISTENCE,
% NSOLVE_CONT_REALVSUNIFORM.

addpath(genpath(pwd));

if ~exist('AlphaStart.mat', 'file')
    error('BuildEquiEnergyCurves:noAlphaStart', 'AlphaStart.mat not found.');
end
AS = load('AlphaStart.mat', 'AlphaBranch');
n_alpha = length(AS.AlphaBranch(1).branch);
alpha_targets = zeros(n_alpha, 1);
for i = 1:n_alpha
    alpha_targets(i) = AS.AlphaBranch(1).branch(i).parameters.problem.alpha;
end
alpha_bound = [min(alpha_targets), max(alpha_targets)];
fprintf('Global alpha bound: [%.6g, %.6g]\n\n', alpha_bound(1), alpha_bound(2));

TraceOptionsDown = struct('DoDown', true, 'DoUp', false, 'MaxDs', 1e-2);
TraceOptionsBoth = struct('DoDown', true, 'DoUp', true,  'MaxDs', 1e-2);

%% ===================== alpha = 1 (top of range; continue down only) =====
fprintf('=== alpha = 1 ===\n');
LogProgress('=== alpha = 1 ===');
[MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(1);
fprintf('Loaded MBranch file at alpha = %.6g.\n\n', alpha_actual);
LogProgress('Loaded MBranch file at alpha = %.6g.', alpha_actual);

Curve0_230   = local_trace_pair(MBranch, PlotData, 0,   230, .1903,  TraceOptionsDown, alpha_bound);
Curvem17_0   = local_trace_pair(MBranch, PlotData, 0,   -17, .2976,  TraceOptionsDown, alpha_bound);
Curvem17_223 = local_trace_pair(MBranch, PlotData, -17, 223, .51963, TraceOptionsDown, alpha_bound);
Curve223_225 = local_trace_pair(MBranch, PlotData, 223, 225, .59436, TraceOptionsDown, alpha_bound);
Curve221_225   = local_trace_pair(MBranch, PlotData, 225, 221, .69731, TraceOptionsDown, alpha_bound);
% 221/225 cross more than once at alpha=1 (see FINDPAIRCROSSINGATALPHA.M's
% "crowded 221/225/229/-17 corner" note) -- three more genuine crossings
% above the first one, each picked out by its own approximate m target.
Curve221_225_2 = local_trace_pair(MBranch, PlotData, 225, 221, .71425, TraceOptionsDown, alpha_bound);
Curve221_225_3 = local_trace_pair(MBranch, PlotData, 225, 221, .73725, TraceOptionsDown, alpha_bound);
Curve221_225_4 = local_trace_pair(MBranch, PlotData, 225, 221, .74712, TraceOptionsDown, alpha_bound);
% Uniform edges of 221 and 225: true E=0 traces (SG2 = -99), anchored at
% the largest-m E=0 crossing at the alpha where each sweep reaches it
% (TRACESINGLEPAIRCOEXISTENCECURVE with ApproxM 'max'). These replace the
% earlier fixed-energy curves (LOCAL_TRACE_FIXED_ENERGY), which followed
% the energy of the last computed point instead of E=0.
Curve221_m99 = TraceSinglePairCoexistenceCurve(221, -99, 0.88, 'max', TraceOptionsBoth, alpha_bound);
Curve225_m99 = TraceSinglePairCoexistenceCurve(225, -99, 0.67, 'max', TraceOptionsBoth, alpha_bound);

%% ===================== alpha ~ 0.60103615 (continue both ways) ==========
fprintf('=== alpha ~ 0.60103615 ===\n');
LogProgress('=== alpha ~ 0.60103615 ===');
[MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(0.60103615);
fprintf('Loaded MBranch file at alpha = %.6g.\n\n', alpha_actual);
LogProgress('Loaded MBranch file at alpha = %.6g.', alpha_actual);

Curve136_223 = local_trace_pair(MBranch, PlotData, 136, 223, .47895, TraceOptionsBoth, alpha_bound);

%% ===================== alpha ~ 0.50002387 (continue both ways) ==========
fprintf('=== alpha ~ 0.50002387 ===\n');
LogProgress('=== alpha ~ 0.50002387 ===');
[MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(0.50002387);
fprintf('Loaded MBranch file at alpha = %.6g.\n\n', alpha_actual);
LogProgress('Loaded MBranch file at alpha = %.6g.', alpha_actual);

Curve0_70    = local_trace_pair(MBranch, PlotData, 0,   70,  .1365, TraceOptionsBoth, alpha_bound);
Curve70_230  = local_trace_pair(MBranch, PlotData, 70,  230, .1552, TraceOptionsBoth, alpha_bound);
Curvem17_136 = local_trace_pair(MBranch, PlotData, -17, 136, .3725, TraceOptionsBoth, alpha_bound);
% Uniform edge of 136 (sigma): true E=0 trace anchored at alpha 0.37; the
% walk needs more steps per direction than the default.
TraceOptions136 = TraceOptionsBoth;
TraceOptions136.MaxStepsPerDirection = 300;
Curve136_m99 = TraceSinglePairCoexistenceCurve(136, -99, 0.37, 'max', TraceOptions136, alpha_bound);

%% ===================== alpha ~ 0.31010335 (continue both ways) ==========
fprintf('=== alpha ~ 0.31010335 ===\n');
LogProgress('=== alpha ~ 0.31010335 ===');
[MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(0.31010335);
fprintf('Loaded MBranch file at alpha = %.6g.\n\n', alpha_actual);
LogProgress('Loaded MBranch file at alpha = %.6g.', alpha_actual);

Curvem17_70  = local_trace_pair(MBranch, PlotData, 70,  -17, .1387,  TraceOptionsBoth, alpha_bound);
Curve136_229 = local_trace_pair(MBranch, PlotData, 229, 136, .33545, TraceOptionsBoth, alpha_bound);

%% ===================== alpha ~ 0.20055082 (continue both ways) ==========
fprintf('=== alpha ~ 0.20055082 ===\n');
LogProgress('=== alpha ~ 0.20055082 ===');
[MBranch, PlotData, alpha_actual] = local_load_MBranch_near_alpha(0.20055082);
fprintf('Loaded MBranch file at alpha = %.6g.\n\n', alpha_actual);
LogProgress('Loaded MBranch file at alpha = %.6g.', alpha_actual);

Curve229_m99 = local_trace_pair(MBranch, PlotData, 229, -99, .2997, TraceOptionsBoth, alpha_bound);

%% ===================== Boundaries found in the filled diagram ===========
% Three boundaries of the filled diagram that no anchor above traces: found
% as winner changes in the rasterized diagram (BUILDPHASEDIAGRAMRASTER)
% without a traced curve, each anchored at the alpha and m listed.
fprintf('=== boundaries from the filled diagram ===\n');
LogProgress('=== boundaries from the filled diagram ===');
Curvem17_230 = TraceSinglePairCoexistenceCurve(-17, 230, 0.60103615, 0.2190, TraceOptionsBoth, alpha_bound);
Curvem17_229 = TraceSinglePairCoexistenceCurve(-17, 229, 0.20055082, 0.2382, TraceOptionsBoth, alpha_bound);
Curve136_225 = TraceSinglePairCoexistenceCurve(136, 225, 0.65165311, 0.5204, TraceOptionsBoth, alpha_bound);

%% ===================== Collect + plot ====================================
% To drop a curve from the figure, comment out BOTH its trace line above
% AND its entry in this list, then rerun -- nothing else needs to change.
% The order fixes the curve numbers used by the proofs (ProofSites.mat,
% ProofResults_Crossings.mat): append new curves at the end.
CoexistenceCurves = local_collect({ ...
    Curve0_230, Curvem17_0, Curvem17_223, Curve223_225, ...
    Curve221_225, Curve221_225_2, Curve221_225_3, Curve221_225_4, Curve221_m99, Curve225_m99, ...
    Curve136_223, ...
    Curve0_70, Curve70_230, Curvem17_136, Curve136_m99, ...
    Curvem17_70, Curve136_229, ...
    Curve229_m99, ...
    Curvem17_230, Curvem17_229, Curve136_225});

n_ok = sum([CoexistenceCurves.LandOK]);
fprintf('%d/%d curve(s) traced successfully (landed and walked).\n', n_ok, numel(CoexistenceCurves));

save('CoexistenceCurves.mat', 'CoexistenceCurves', 'alpha_bound', '-v7.3');
fprintf('Saved CoexistenceCurves.mat\n');

local_plot_curves(CoexistenceCurves, 'EquiEnergyCurves', 'Phase Coexistence Curves');

%% ========================================================================
function C = local_trace_pair(MBranch, PlotData, SG1, SG2, target, TraceOptions, alpha_bound)
% Finds the (SG1,SG2) crossing at this one alpha NEAREST the given
% approximate m (or the LARGEST one, if TARGET is 'max') directly from
% each SG's own energy-vs-m sweep (FINDPAIRCROSSINGATALPHA.M -- NOT
% restricted to pairs adjacent in the dominant-energy envelope there,
% unlike FIND_ALL_MINIMUM_CROSSINGS.M), then traces it: by
% TRACECOEXISTENCECURVE.M for two real space groups, or by
% TRACEREALVSUNIFORMCURVE.M when one side is the uniform state (-99).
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
function C = local_collect(List)
% Concatenate curve structs whose field sets differ (local_trace_pair and
% TraceSinglePairCoexistenceCurve fill slightly different fields): missing
% fields are added empty, and every entry takes the first one's field order.
% Empty entries (a trace that found nothing) are dropped.
List = List(~cellfun('isempty', List));
names = {};
for k = 1:numel(List)
    names = union(names, fieldnames(List{k}), 'stable');
end
C = [];
for k = 1:numel(List)
    c = List{k};
    for f = setdiff(names, fieldnames(c))'
        c.(f{1}) = [];
    end
    c = orderfields(c, names);
    C = [C, c]; %#ok<AGROW>
end
end

%% ========================================================================
function C = local_extend_to_origin(C, alpha_bound)
% If the curve's downward walk ran cleanly off the bottom of the master
% alpha grid (HALTDOWN==0 -- the while-loop's own boundary condition
% failed, as opposed to a Newton failure (1), kappa going complex (5),
% collapse to the trivial solution (6), or MaxStepsPerDirection (2) -- see
% TRACECOEXISTENCECURVE.M/TRACEREALVSUNIFORMCURVE.M's LOCAL_FOLLOW_*
% haltflag convention) rather than stopping for some other reason, prepend
% the idealized bifurcation point (m,alpha)=(0,0): near bifurcation every
% branch's own (alpha,m) path is a ray through the origin (alpha ~
% frac*m^2, see BuildStartingBranches.m), so both go to zero together.
% AllXa/AllXb at the appended point are just copies of the nearest real
% point (NOT a solved profile) -- kept only so the struct arrays stay
% uniform in length; nothing downstream reads them at the origin.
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
% Loads the MBranch_alpha_*.mat file whose own alpha is closest to
% TARGET_ALPHA. Filenames encode alpha directly (e.g.
% MBranch_alpha_0.31959879.mat), so the match is done by parsing names
% rather than loading every file just to compare -- there can be hundreds
% of them. Prefers a "_refined.mat" companion automatically (see
% FINDMBRANCHFILES.M).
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
% Converts one FINDPAIRCROSSINGATALPHA.M Result (a single crossing at one
% alpha) into the single-seed-point "type" struct TRACECOEXISTENCECURVE.M
% expects -- canonical SG1<SG2 order, preferring each phase's *_right
% warm-start solution, falling back to *_left (same convention as
% LABELENERGYINTERSECTIONTYPES.M's own pick_sol/flattening step).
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
% Converts one FINDPAIRCROSSINGATALPHA.M Result where one side is the
% uniform state (SG==-99) into the single-phase seed struct
% TRACEREALVSUNIFORMCURVE.M expects -- just the REAL phase's warm-start
% solution (the uniform side has none to pick: solA_*/solB_* on that side
% are always empty).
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

%% ========================================================================
function local_plot_curves(CoexistenceCurves, FileStem, TitleStr)
figure('Position', [100, 100, 1200, 800]);
hold on;
colors = lines(max(numel(CoexistenceCurves), 1));
legend_entries = {};
for i = 1:numel(CoexistenceCurves)
    C = CoexistenceCurves(i);
    if ~C.LandOK || isempty(C.AllAlpha)
        continue;
    end
    SGlabel = sprintf('%d/%d', C.SG1, C.SG2);
    if C.SG2 == -99
        if isfield(C, 'IsFixedEnergy') && C.IsFixedEnergy
            SGlabel = sprintf('%d (fixed E)', C.SG1);
        else
            SGlabel = sprintf('%d/uniform', C.SG1);
        end
    end
    plot(C.AllM, C.AllAlpha, '-', 'Color', colors(i, :), 'LineWidth', 1.5);
    legend_entries{end+1} = SGlabel; %#ok<AGROW>
end
xlabel('m (mean)', 'FontSize', 14);
ylabel('\alpha', 'FontSize', 14);
title(TitleStr, 'FontSize', 16);
if ~isempty(legend_entries)
    legend(legend_entries, 'Location', 'eastoutside');
end
hold off;
savefig([FileStem '.fig']);
saveas(gcf, [FileStem '.png']);
fprintf('Saved %s.fig / .png\n', FileStem);
end

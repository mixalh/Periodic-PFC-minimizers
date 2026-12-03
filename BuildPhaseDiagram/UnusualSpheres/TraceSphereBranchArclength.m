% TraceSphereBranchArclength.m
% Replacement for MergeUnusualSpheresIntoAlphaBranch.m's hop-chain,
% motivated by CONFIRMED folds in alpha (CheckSphereAlphaArclengthFolds.m):
% a monotonic-alpha walk (ContinueInParamsPC.m, what the hop-chain uses)
% cannot represent alpha reversing at all, however finely stepped -- it
% just lands on whatever OTHER solution exists at the next prescribed
% alpha, past the point a real continuation would have turned around.
% Confirmed independently by CheckSphereStartingBranchJumps.m (real
% oscillations in E/|kappa|/ProjExtra right at the hop-chain anchor, not
% just downstream) and by RelaxSphereStartingBranch.m needing increasingly
% elaborate neighbor-search/escalation machinery just to patch individual
% points after the fact.
%
% METHOD: trace the WHOLE branch in ONE continuous pseudo-arclength walk
% (NSolve_Cont_AlphaMCap.m), letting alpha be READ OFF the converged point
% rather than prescribed, with m riding the SAME path the hop-chain always
% intended (m = min(m_LB, C*sqrt(alpha)), see m_path_fn.m) via the chain
% rule rather than being held fixed or stepped independently. Because this
% is genuine arclength continuation, it follows the branch through a fold
% in alpha exactly the way ContMPA.m already follows folds in m for the
% per-alpha sweep -- no monotonicity assumption anywhere.
%
% Where the branch folds, the SAME alpha value is visited more than once
% by the trace, each visit generally landing on a DIFFERENT sheet (that's
% what a fold IS). Rather than trying to guess which sheet is "right", for
% every master-grid alpha checkpoint this collects EVERY crossing of that
% alpha found anywhere in the trace, lands precisely on each one (a short
% Newton polish, warm-started from the nearest trace point), and keeps
% whichever valid crossing has the LOWEST ENERGY as that checkpoint's
% anchor -- directly answering the actual question ("which of the
% available branches is the physically relevant, lower-energy one") rather
% than hoping a single one-directional walk happens to find it.
%
% INPUT   UnusualSpheresSimple_Results.mat  (Results, verified LB solutions
%                                             for SG 223/136)
%         UnusualSpheres/FindHCP_Results.mat (Results, verified non-trivial
%                                             SG 194 solutions found across
%                                             a spread of alpha -- see
%                                             FINDHCPFROMWYCKOFF.M; unlike
%                                             223/136's single LB point,
%                                             this has several candidates,
%                                             so the one closest to the
%                                             middle of the master alpha
%                                             grid is used as the single
%                                             arclength anchor, to give the
%                                             two-directional trace the
%                                             best chance of covering the
%                                             whole grid)
%         AlphaStart.mat                    (AlphaBranch(1).branch -- only
%                                             for the master alpha_targets
%                                             grid, exactly as
%                                             MergeUnusualSpheresIntoAlphaBranch.m
%                                             itself reads it)
% OUTPUT  AlphaStart_Spheres_arclength.mat  (SphereBranch, alpha_targets,
%          RunParamsSpheres -- same layout as AlphaStart_Spheres.mat, a
%          drop-in replacement once you're happy with it; non-destructive,
%          does not touch AlphaStart.mat, AlphaStart_Spheres.mat, or
%          anything else)

clear;
CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(CodeRoot));
BuildPhaseDiagramDir = fullfile(CodeRoot, 'BuildPhaseDiagram');

%% Options
% MUST MATCH MergeUnusualSpheresIntoAlphaBranch.m's own Options -- this
% traces the SAME intended m(alpha) path, just correctly (via arclength)
% instead of via a monotonic-alpha walk.
mmax_factor        = 1.3;
mmax_alpha_divisor = 3;
MarginFrac         = 0.95;
C = MarginFrac * mmax_factor / sqrt(mmax_alpha_divisor);   % m_path_fn's C: m = min(m_LB, C*sqrt(alpha))

SurviveFrac       = 0.1;
MaxPolishIters    = 8;
PolishKappaRelTol = 1e-9;

MaxStepsPerDirection = 8000;   % generous: one continuous trace now covers
                                % the WHOLE master-grid alpha range, not a
                                % short single hop
KappaImagRelTol = 1e-6;

%% Load inputs
results_file = fullfile(BuildPhaseDiagramDir, 'UnusualSpheresSimple_Results.mat');
if ~exist(results_file, 'file')
    error('TraceSphereBranchArclength:noResults', '%s not found.', results_file);
end
R = load(results_file, 'Results');
Results = R.Results;

hcp_results_file = fullfile(BuildPhaseDiagramDir, 'UnusualSpheres', 'FindHCP_Results.mat');

alphastart_file = fullfile(BuildPhaseDiagramDir, 'AlphaStart.mat');
if ~exist(alphastart_file, 'file')
    error('TraceSphereBranchArclength:noAlphaStart', ...
        '%s not found -- run BuildStartingBranches.m first.', alphastart_file);
end
AS = load(alphastart_file, 'AlphaBranch');
n_alpha = length(AS.AlphaBranch(1).branch);
alpha_targets = zeros(n_alpha, 1);
for i = 1:n_alpha
    alpha_targets(i) = AS.AlphaBranch(1).branch(i).parameters.problem.alpha;
end
fprintf('Master alpha grid: %d points, range [%.6g, %.6g]\n', ...
    n_alpha, min(alpha_targets), max(alpha_targets));
alpha_bound = [min(alpha_targets), max(alpha_targets)];

Provenance = get_run_provenance();

SGsToTrace = [223, 136, 194];
SphereBranch = repmat(struct('branch', [], 'SG', []), 1, numel(SGsToTrace));

for si = 1:numel(SGsToTrace)
    SG = SGsToTrace(si);
    SphereBranch(si).SG = SG;

    if SG == 194
        % FindHCPFromWyckoff.m's Results has one row per (alpha,m) TARGET
        % tried, all SG 194, not one row per SG -- pick the verified
        % non-trivial candidate closest to the middle of the master alpha
        % grid as the single arclength anchor (see header note).
        if ~exist(hcp_results_file, 'file')
            fprintf('\n=== SG %d: %s not found -- branch left empty ===\n', SG, hcp_results_file);
            SphereBranch(si).branch = repmat(struct('x',[],'parameters',[],'E',[],'SG',SG), 1, n_alpha);
            continue;
        end
        RH = load(hcp_results_file, 'Results');
        ResultsHCP = RH.Results;
        valid = arrayfun(@(e) ~isempty(e.x) && isempty(e.error) && ...
            isfinite(e.bnorm) && e.bnorm > 1e-6 && e.nontrivial, ResultsHCP);
        if ~any(valid)
            fprintf('\n=== SG %d: no nontrivial verified solution in %s -- branch left empty ===\n', ...
                SG, hcp_results_file);
            SphereBranch(si).branch = repmat(struct('x',[],'parameters',[],'E',[],'SG',SG), 1, n_alpha);
            continue;
        end
        idxs = find(valid);
        alphas = [ResultsHCP(idxs).alpha];
        [~, pick] = min(abs(alphas - mean(alpha_bound)));
        r = ResultsHCP(idxs(pick));
        fprintf('  SG 194: using target alpha=%.6g (of %d verified candidate(s), range [%.6g,%.6g]) as arclength anchor.\n', ...
            r.alpha, numel(idxs), min(alphas), max(alphas));
    else
        ri = find([Results.SG] == SG, 1);
        if isempty(ri)
            fprintf('\n=== SG %d: not found in %s -- branch left empty ===\n', SG, results_file);
            SphereBranch(si).branch = repmat(struct('x',[],'parameters',[],'E',[],'SG',SG), 1, n_alpha);
            continue;
        end
        r = Results(ri);
        if isempty(r.x) || isnan(r.bnorm) || r.bnorm <= 1e-6 || ~isempty(r.error)
            fprintf('\n=== SG %d: no nontrivial verified LB solution -- branch left empty ===\n', SG);
            SphereBranch(si).branch = repmat(struct('x',[],'parameters',[],'E',[],'SG',SG), 1, n_alpha);
            continue;
        end
    end

    x0 = r.x;
    parameters0 = r.parameters;
    parameters0.problem.fixeddomain = false;
    m_LB     = parameters0.problem.mean;
    alpha_LB = parameters0.problem.alpha;

    [~, Rextra] = WyckoffCoordinatesSplit(SG);
    extra_start = ProjExtra(Rextra, parameters0, x0.b);

    fprintf('\n=== SG %d: tracing from (m,alpha)=(%.6g,%.6g), extra_start=%.4e ===\n', ...
        SG, m_LB, alpha_LB, extra_start);

    ds0 = 1e-4 * max(1, abs(alpha_LB));

    [aDown, mDown, EDown, XDown, haltDown] = local_follow_path(x0, parameters0, -1, ...
        alpha_bound, ds0, MaxStepsPerDirection, m_LB, C, KappaImagRelTol);
    [aUp, mUp, EUp, XUp, haltUp] = local_follow_path(x0, parameters0, +1, ...
        alpha_bound, ds0, MaxStepsPerDirection, m_LB, C, KappaImagRelTol);

    fprintf('  downward walk: %d point(s), haltflag=%d, reached alpha=%.6g\n', numel(aDown), haltDown, aDown(end));
    fprintf('  upward walk:   %d point(s), haltflag=%d, reached alpha=%.6g\n', numel(aUp), haltUp, aUp(end));

    % Merge into one trace, in natural arclength order (down-walk reversed
    % so the whole thing runs from the smallest alpha reached to the
    % largest, through the LB point) -- NOT sorted by alpha, since alpha
    % can be non-monotonic (that's the whole point).
    AllAlpha = [fliplr(aDown(2:end)), aUp];
    AllM     = [fliplr(mDown(2:end)), mUp];
    AllE     = [fliplr(EDown(2:end)), EUp];
    AllX     = [fliplr(XDown(2:end)), XUp];

    da = diff(AllAlpha);
    n_folds = sum(da(1:end-1).*da(2:end) < 0);
    fprintf('  %d fold(s) in alpha found along the full trace (%d point(s) total).\n', n_folds, numel(AllAlpha));

    %% Extract, per master-grid checkpoint, every crossing and keep the lowest-energy one
    branch = repmat(struct('x',[],'parameters',[],'E',[],'SG',SG), 1, n_alpha);
    n_reached = 0;
    n_multi = 0;
    for idx = 1:n_alpha
        a_i = alpha_targets(idx);
        candidates = local_extract_crossings(AllAlpha, AllM, AllE, AllX, a_i, ...
            parameters0, SG, Rextra, extra_start, SurviveFrac, ...
            MaxPolishIters, PolishKappaRelTol, KappaImagRelTol, m_LB, C);
        if isempty(candidates)
            continue;
        end
        [~, best] = min([candidates.E]);
        branch(idx) = struct('x', candidates(best).x, 'parameters', candidates(best).parameters, ...
            'E', candidates(best).E, 'SG', SG);
        n_reached = n_reached + 1;
        if numel(candidates) > 1
            n_multi = n_multi + 1;
            fprintf('    idx=%4d  alpha=%.6g :  %d valid crossing(s), kept E=%+.6e (others: %s)\n', ...
                idx, a_i, numel(candidates), candidates(best).E, ...
                mat2str([candidates([1:best-1, best+1:end]).E], 6));
        end
    end
    fprintf('SG %d: %d/%d master-grid alpha points reached (%d had multiple valid crossings to choose from).\n', ...
        SG, n_reached, n_alpha, n_multi);

    SphereBranch(si).branch = branch;
end

%% Save -- non-destructive, same layout as AlphaStart_Spheres.mat
RunParamsSpheres = struct('Method', 'arclength (TraceSphereBranchArclength.m)', ...
    'mmax_factor', mmax_factor, 'mmax_alpha_divisor', mmax_alpha_divisor, ...
    'MarginFrac', MarginFrac, 'SurviveFrac', SurviveFrac, ...
    'MaxStepsPerDirection', MaxStepsPerDirection, ...
    'n_alpha', n_alpha, 'ResultsSource', {{'UnusualSpheresSimple_Results.mat', hcp_results_file}}, ...
    'AlphaStartSource', 'AlphaStart.mat', 'Provenance', Provenance);

out_file = fullfile(BuildPhaseDiagramDir, 'AlphaStart_Spheres_arclength.mat');
save(out_file, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
fprintf('\nSaved %s\n', out_file);
fprintf('If happy with it: AlphaBranch = [AlphaBranch_existing, SphereBranch] in place of the current SG\n');
fprintf('223/136 branches in AlphaStart.mat, then rerun from PrepareMBranchesForSphereRerun.m onward.\n');

%% ------------------------------------------------------------------
function [AlphaVec, MVec, EVec, XVec, haltflag] = local_follow_path(x0, parameters0, DIR, ...
    alpha_bound, ds0, max_steps, m_LB, C, kappa_imag_reltol)
% Pseudo-arclength walk along Y=[b;kappa;alpha], with m computed from
% alpha at every step via m_path_fn (not held fixed, not prescribed by a
% monotonic schedule) -- see NSolve_Cont_AlphaMCap.m. Direction DIR=+1/-1;
% stops when alpha exits alpha_bound, max_steps is reached, or Newton
% fails irrecoverably (ds shrunk to dsmin with no accepted step after
% several retries). No tensor resizing mid-walk (see file header on
% CheckSphereAlphaArclengthFolds.m for the same accepted simplification --
% if this becomes a real limitation, a halt here says so explicitly
% rather than silently drifting).
haltflag = 0;
Nopt = 6;
dsmin = ds0 / 1000;
dsmax = min(1000*ds0, 1e-1);
ds = ds0;

alpha = parameters0.problem.alpha;
[m, ~] = m_path_fn(alpha, m_LB, C);
parameters0.problem.mean = m;
E0 = determineE(x0, parameters0);

AlphaVec = alpha;
MVec = m;
EVec = E0;
XVec = x0;

dalpha_probe = 1e-6; %#ok<NASGU> -- unused directly; kept for documentation parity with ContMPA's Wrapper
[~, dm_dalpha0] = m_path_fn(alpha, m_LB, C);
Falpha = AnalyticDFDalpha(x0, parameters0);
Fm     = AnalyticDFDm(x0, parameters0);
Fs0    = Falpha + Fm*dm_dalpha0;
[~, DF] = determineDF_Cached(x0, parameters0);
bb = DF \ Fs0;
dads = 1 / sqrt(1 + norm(bb)^2);
dbds = bb * dads;
YDot = DIR * [dbds; dads];
YOld = [x0.b; x0.kappa; alpha];
YPred = YOld + ds * YDot;

M = numel(x0.b);

k = 0;
retry = 0;
while alpha >= alpha_bound(1) && alpha <= alpha_bound(2) && k < max_steps
    [Y, YDotNew, flag, res, nits] = NSolve_Cont_AlphaMCap(YPred, YDot, parameters0, m_LB, C);

    if flag ~= 0 || isnan(res)
        if ds <= 1.01 * dsmin
            retry = retry + 1;
            if retry > 3
                haltflag = 1;
                break;
            end
        end
        ds = max(ds / 10, dsmin);
        YPred = YOld + ds * YDot;
        k = k + 1;
        continue;
    end
    retry = 0;

    alpha = Y(end);
    x.b = Y(1:M);
    x.kappa = Y(M+1:end-1);
    if max(abs(imag(x.kappa))) > kappa_imag_reltol * max(abs(x.kappa))
        % Non-negligible imaginary kappa -- not a real physical point (see
        % MergeUnusualSpheresIntoAlphaBranch.m's local_hop for the same
        % check/rationale). Treat like a failed step: shrink and retry
        % rather than recording a bogus point.
        if ds <= 1.01 * dsmin
            retry = retry + 1;
            if retry > 3
                haltflag = 5;
                break;
            end
        end
        ds = max(ds / 10, dsmin);
        YPred = YOld + ds * YDot;
        k = k + 1;
        continue;
    end
    x.kappa = real(x.kappa);

    [m, ~] = m_path_fn(alpha, m_LB, C);
    parameters0.problem.mean = m;
    parameters0.problem.alpha = alpha;
    E = determineE(x, parameters0);

    AlphaVec(end+1) = alpha; %#ok<AGROW>
    MVec(end+1) = m; %#ok<AGROW>
    EVec(end+1) = E; %#ok<AGROW>
    XVec(end+1) = x; %#ok<AGROW>

    fac = max(0.5, min(2, sqrt(Nopt / max(nits,1))));
    ds = max(dsmin, min(dsmax, fac * ds));

    YOld = Y;
    YDot = YDotNew;
    YPred = Y + ds * YDot;
    k = k + 1;
end

if k >= max_steps
    haltflag = 2;
end
end

%-----------------------------------------------
function candidates = local_extract_crossings(AllAlpha, AllM, AllE, AllX, a_i, ...
    parameters0, SG, Rextra, extra_start, survive_frac, max_polish_iters, ...
    polish_kappa_reltol, kappa_imag_reltol, m_LB, C)
% Finds every bracketing pair in the trace where alpha crosses a_i (or
% lands on it near-exactly), lands precisely on a_i via a short warm-started
% Newton solve + kappa polish from the nearer bracketing point, and returns
% every candidate that passes the same reality/survival checks
% MergeUnusualSpheresIntoAlphaBranch.m's local_hop always required.
candidates = struct('x', {}, 'parameters', {}, 'E', {});
n = numel(AllAlpha);
diffs = AllAlpha - a_i;

for k = 1:(n-1)
    d1 = diffs(k); d2 = diffs(k+1);
    if d1 == 0
        cand_idx = k;
    elseif d2 == 0
        cand_idx = k+1;
    elseif d1*d2 < 0
        if abs(d1) <= abs(d2)
            cand_idx = k;
        else
            cand_idx = k+1;
        end
    else
        continue;
    end

    x_warm = AllX(cand_idx);
    par_warm = parameters0;
    par_warm.problem.alpha = a_i;
    par_warm.problem.mean  = m_path_fn(a_i, m_LB, C);
    par_warm.problem.fixeddomain = false;

    try
        [x_landed, par_landed] = computezero(x_warm, par_warm);
    catch
        continue;
    end
    if max(abs(imag(x_landed.kappa))) > kappa_imag_reltol * max(abs(x_landed.kappa))
        continue;
    end
    x_landed.kappa = real(x_landed.kappa);

    [x_polished, par_polished] = local_polish_kappa(x_landed, par_landed, max_polish_iters, polish_kappa_reltol);
    if max(abs(imag(x_polished.kappa))) > kappa_imag_reltol * max(abs(x_polished.kappa))
        continue;
    end
    x_polished.kappa = real(x_polished.kappa);

    if norm(x_polished.b) <= 1e-6
        continue;
    end
    if abs(ProjExtra(Rextra, par_polished, x_polished.b)) < survive_frac * abs(extra_start)
        continue;
    end

    E_landed = determineE(x_polished, par_polished);

    % Dedup: skip if this candidate is essentially identical (same E to
    % high precision) to one already kept -- adjacent bracketing pairs
    % along a smoothly-varying stretch of the trace would otherwise all
    % land on the SAME physical point and get counted as separate
    % "crossings".
    is_dup = false;
    for c = 1:numel(candidates)
        if abs(candidates(c).E - E_landed) < 1e-10 * max(1, abs(E_landed))
            is_dup = true;
            break;
        end
    end
    if is_dup
        continue;
    end

    candidates(end+1) = struct('x', x_polished, 'parameters', par_polished, 'E', E_landed); %#ok<AGROW>
end
end

%-----------------------------------------------
function [x_out, par_out] = local_polish_kappa(x_in, par_in, max_iters, kappa_reltol)
% Faithful copy of MergeUnusualSpheresIntoAlphaBranch.m's local_polish_kappa.
x_out = x_in;
par_out = par_in;
par_out.problem.fixeddomain = false;
par_out.problem.kappa = x_out.kappa;

kappa_prev = x_out.kappa;
for it = 1:max_iters
    try
        [x_next, par_next] = computezero(x_out, par_out);
    catch
        break;
    end
    kappa_change = norm(x_next.kappa - kappa_prev) / max(norm(kappa_prev), 1e-12);
    x_out = x_next;
    par_out = par_next;
    par_out.problem.kappa = x_out.kappa;
    if kappa_change < kappa_reltol
        break;
    end
    kappa_prev = x_out.kappa;
end
end

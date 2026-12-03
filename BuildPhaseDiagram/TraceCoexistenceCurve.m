function CoexCurve = TraceCoexistenceCurve(type_entry, alpha_bound, Options)
%TRACECOEXISTENCECURVE  Traces one labeled coexistence-curve "type" (one
%   entry of EnergyIntersectionTypes.mat, from
%   LABELENERGYINTERSECTIONTYPES.M) by DIRECT continuation of the combined
%   system Fa=0, Fb=0, Ea=Eb (NSOLVE_CONT_COEXISTENCE.M) -- i.e. it walks
%   the actual phase boundary between SG1 and SG2 in the (alpha,m) plane,
%   rather than reconstructing it after the fact from independent,
%   per-alpha m-sweeps of each phase (FIND_ALL_MINIMUM_CROSSINGS.M), which
%   is vulnerable to either phase's sweep picking the wrong competing
%   branch mid-sweep -- the root cause of the jagged -17/223 interface.
%
%   STEP 1 -- LAND: pick the type's seed point (closest to its median
%   alpha, the most likely to be well-resolved) and run
%   NSOLVE_CONT_COEXISTENCE.M with m PINNED exactly at that point's
%   m_star (YDot = unit vector in m, YPred(end) = m_star -- see that
%   file's header), solving for (xa,xb,alpha) so as to land EXACTLY on
%   the curve, independent of the seed's own interpolation error.
%
%   STEP 2 -- TRACE: from the landed point, build a genuine tangent
%   direction for the full combined system (excluding the m-column to
%   solve for d(xa,xb,alpha)/dm, falling back to excluding the
%   alpha-column if that's ill-conditioned), then walk the curve in both
%   directions via pseudo-arclength continuation (same step-adaptation
%   pattern as LOCAL_FOLLOW_PATH in TRACESPHEREBRANCHARCLENGTH.M), until
%   alpha exits ALPHA_BOUND, m exits Options.MBound, either solution
%   collapses to triviality, kappa goes non-negligibly complex, or
%   MaxStepsPerDirection is hit.
%
%   INPUT
%     type_entry  - one element of IntersectionTypes (EnergyIntersectionTypes.mat)
%     alpha_bound - [alpha_min, alpha_max], global master-grid bound
%     Options     - (optional) struct, fields (defaults shown):
%                     .MBound               [0, 2]
%                     .MaxStepsPerDirection 4000
%                     .KappaImagRelTol      1e-6
%                     .CollapseTol          1e-6   (norm(x.b) below this = trivial)
%                     .ds0Rel               1e-4   (initial step, relative to |alpha_seed|)
%                     .MaxDs                1e-2   (hard cap on the adaptive step size)
%                     .DoDown               true   (continue toward decreasing alpha)
%                     .DoUp                 true   (continue toward increasing alpha)
%
%   OUTPUT  CoexCurve struct:
%     .SG1, .SG2, .type_id
%     .AllAlpha, .AllM, .AllE          (E = Ea = Eb along the curve, to Newton tolerance)
%     .AllXa, .AllXb                   (struct arrays, .b/.kappa each step)
%     .LandOK, .haltDown, .haltUp
%     .ParamsTemplateA, .ParamsTemplateB  (the landed, pre-walk parameters
%        struct for each phase -- .sizing/.RealGroup/.problem.SG are FIXED
%        for the entire walk, never resized mid-continuation, so these are
%        valid templates for reconstructing a full parameters struct at
%        ANY stored (alpha,m,x) point on the curve: just overwrite
%        .problem.alpha/.mean/.kappa. Needed post hoc by
%        VERIFYCOEXISTENCECROSSING.M, which has no other way to recover
%        the K/N a given curve was actually traced with.)
%
%   See also NSOLVE_CONT_COEXISTENCE, LABELENERGYINTERSECTIONTYPES,
%   TRACEALLCOEXISTENCECURVES, ANALYTICDEDALPHA, ANALYTICDEDM.

if nargin < 3 || isempty(Options)
    Options = struct();
end
MBound               = getopt(Options, 'MBound', [0, 2]);
MaxStepsPerDirection = getopt(Options, 'MaxStepsPerDirection', 4000);
KappaImagRelTol      = getopt(Options, 'KappaImagRelTol', 1e-6);
CollapseTol          = getopt(Options, 'CollapseTol', 1e-6);
ds0Rel               = getopt(Options, 'ds0Rel', 1e-4);
MaxDs                = getopt(Options, 'MaxDs', 1e-2);
DoDown               = getopt(Options, 'DoDown', true);
DoUp                 = getopt(Options, 'DoUp', true);

CoexCurve = struct('SG1', type_entry.SG1, 'SG2', type_entry.SG2, 'type_id', type_entry.type_id, ...
    'AllAlpha', [], 'AllM', [], 'AllE', [], 'AllXa', [], 'AllXb', [], ...
    'LandOK', false, 'haltDown', -1, 'haltUp', -1, ...
    'ParamsTemplateA', [], 'ParamsTemplateB', []);

%% Pick the seed point closest to the type's median alpha
alphas = [type_entry.points.alpha];
[~, seed_idx] = min(abs(alphas - median(alphas)));
seed = type_entry.points(seed_idx);

xa0 = seed.sol1.x;
xb0 = seed.sol2.x;
parameters_a = seed.sol1.parameters;
parameters_b = seed.sol2.parameters;
parameters_a.problem.fixeddomain = false;
parameters_b.problem.fixeddomain = false;
parameters_a.problem.alpha = seed.alpha;
parameters_b.problem.alpha = seed.alpha;

Ma = numel(xa0.b); Ja = numel(xa0.kappa);
Mb = numel(xb0.b); Jb = numel(xb0.kappa);
na = Ma + Ja; nb = Mb + Jb;
ntot = na + nb + 2;

%% STEP 1: land exactly at m = m_star
Y0 = [xa0.b(:); xa0.kappa(:); xb0.b(:); xb0.kappa(:); seed.alpha; seed.m_star];
YDotPin = zeros(ntot, 1); YDotPin(end) = 1;

[Yland, ~, flagLand, resLand] = NSolve_Cont_Coexistence(Y0, YDotPin, parameters_a, parameters_b, Ma, Ja, Mb, Jb);

if flagLand ~= 0 || resLand > 1e-9
    fprintf('TraceCoexistenceCurve: SG(%d,%d) type %d FAILED TO LAND (flag=%d, res=%.3e) -- skipping.\n', ...
        type_entry.SG1, type_entry.SG2, type_entry.type_id, flagLand, resLand);
    LogProgress('SG(%d,%d) type %d FAILED TO LAND (flag=%d, res=%.3e) -- skipping.', ...
        type_entry.SG1, type_entry.SG2, type_entry.type_id, flagLand, resLand);
    return;
end
CoexCurve.LandOK = true;

xa.b = Yland(1:Ma); xa.kappa = Yland(Ma+(1:Ja));
xb.b = Yland(na+(1:Mb)); xb.kappa = Yland(na+Mb+(1:Jb));
alpha0 = Yland(end-1);
m0     = Yland(end);
parameters_a.problem.alpha = alpha0; parameters_a.problem.mean = m0;
parameters_b.problem.alpha = alpha0; parameters_b.problem.mean = m0;
E0 = determineE(xa, parameters_a);

% Capture BEFORE handing to local_follow_coexistence: MATLAB structs are
% passed by value, so parameters_a/parameters_b here are never mutated by
% either walk below -- exactly the fixed (sizing/RealGroup/SG) template
% every later point on this curve shares (see header note).
CoexCurve.ParamsTemplateA = parameters_a;
CoexCurve.ParamsTemplateB = parameters_b;

%% STEP 2: build the real tangent at the landed point, walk both ways
ds0 = ds0Rel * max(1, abs(alpha0));

if DoDown
    [aDown, mDown, EDown, XaDown, XbDown, haltDown] = local_follow_coexistence( ...
        xa, xb, parameters_a, parameters_b, Ma, Ja, Mb, Jb, -1, alpha_bound, MBound, ...
        ds0, MaxDs, MaxStepsPerDirection, KappaImagRelTol, CollapseTol);
else
    aDown = alpha0; mDown = m0; EDown = E0; XaDown = xa; XbDown = xb; haltDown = -1;
end
if DoUp
    [aUp, mUp, EUp, XaUp, XbUp, haltUp] = local_follow_coexistence( ...
        xa, xb, parameters_a, parameters_b, Ma, Ja, Mb, Jb, +1, alpha_bound, MBound, ...
        ds0, MaxDs, MaxStepsPerDirection, KappaImagRelTol, CollapseTol);
else
    aUp = alpha0; mUp = m0; EUp = E0; XaUp = xa; XbUp = xb; haltUp = -1;
end

CoexCurve.AllAlpha = [fliplr(aDown(2:end)), alpha0, aUp(2:end)];
CoexCurve.AllM     = [fliplr(mDown(2:end)), m0,     mUp(2:end)];
CoexCurve.AllE     = [fliplr(EDown(2:end)), E0,     EUp(2:end)];
CoexCurve.AllXa    = [fliplr(XaDown(2:end)), xa, XaUp(2:end)];
CoexCurve.AllXb    = [fliplr(XbDown(2:end)), xb, XbUp(2:end)];
CoexCurve.haltDown = haltDown;
CoexCurve.haltUp   = haltUp;

fprintf('SG(%d,%d) type %d: landed OK, traced %d point(s) total (down: %d pt/halt=%d, up: %d pt/halt=%d)\n', ...
    type_entry.SG1, type_entry.SG2, type_entry.type_id, numel(CoexCurve.AllAlpha), ...
    numel(aDown), haltDown, numel(aUp), haltUp);
LogProgress('SG(%d,%d) type %d: landed OK, traced %d point(s) total (down: %d pt/halt=%d, up: %d pt/halt=%d)', ...
    type_entry.SG1, type_entry.SG2, type_entry.type_id, numel(CoexCurve.AllAlpha), ...
    numel(aDown), haltDown, numel(aUp), haltUp);

end

%% ========================================================================
function val = getopt(Options, name, default)
if isfield(Options, name) && ~isempty(Options.(name))
    val = Options.(name);
else
    val = default;
end
end

%% ========================================================================
function [AlphaVec, MVec, EVec, XaVec, XbVec, haltflag] = local_follow_coexistence( ...
    xa0, xb0, parameters_a0, parameters_b0, Ma, Ja, Mb, Jb, DIR, alpha_bound, m_bound, ...
    ds0, max_ds, max_steps, kappa_imag_reltol, collapse_tol)
% Pseudo-arclength walk of the combined coexistence system, direction
% DIR=+1/-1. Mirrors LOCAL_FOLLOW_PATH in TRACESPHEREBRANCHARCLENGTH.M
% (same step-adaptation idea), generalized to two independent phases tied
% together by the Ea=Eb row.

haltflag = 0;
Nopt = 6;
dsmin = ds0 / 1000;
dsmax = min(1000*ds0, max_ds);
ds = ds0;

na = Ma + Ja; nb = Mb + Jb; ntot = na + nb + 2;

alpha = parameters_a0.problem.alpha;
m     = parameters_a0.problem.mean;
E0 = determineE(xa0, parameters_a0);

AlphaVec = alpha; MVec = m; EVec = E0;
XaVec = xa0; XbVec = xb0;

%% Initial tangent (see COEXISTENCETANGENT.M -- shared with
%  VERIFYCOEXISTENCECROSSING.M, which recomputes the same tangent on
%  demand at an arbitrary stored curve point).
YDot = CoexistenceTangent(xa0, xb0, parameters_a0, parameters_b0, Ma, Ja, Mb, Jb, DIR);

YOld = [xa0.b; xa0.kappa; xb0.b; xb0.kappa; alpha; m];
YPred = YOld + ds * YDot;

k = 0;
retry = 0;
% k==0 (the very first step away from the just-landed point) always
% runs regardless of where that point sits relative to alpha_bound: the
% landing step pins m but solves for alpha too, so the landed alpha can
% overshoot a hair past alpha_bound on either side of a near-boundary
% anchor (e.g. an anchor placed exactly at alpha_bound's own edge) purely
% from the seed's interpolation error -- without this, BOTH directions'
% walks would see the entry check fail before taking a single step, even
% the direction walking straight back into the valid range. Every
% subsequent iteration still enforces the normal bound check.
while (k == 0 || (alpha >= alpha_bound(1) && alpha <= alpha_bound(2))) && ...
      m >= m_bound(1) && m <= m_bound(2) && k < max_steps

    [Y, YDotNew, flag, res, nits] = NSolve_Cont_Coexistence(YPred, YDot, parameters_a0, parameters_b0, Ma, Ja, Mb, Jb);

    if flag ~= 0 || isnan(res)
        if ds <= 1.01*dsmin
            retry = retry + 1;
            if retry > 3
                haltflag = 1;
                break;
            end
        end
        ds = max(ds/10, dsmin);
        YPred = YOld + ds*YDot;
        k = k + 1;
        continue;
    end
    retry = 0;

    xa.b = Y(1:Ma); xa.kappa = Y(Ma+(1:Ja));
    xb.b = Y(na+(1:Mb)); xb.kappa = Y(na+Mb+(1:Jb));
    if max(abs(imag(xa.kappa))) > kappa_imag_reltol*max(abs(xa.kappa)) || ...
       max(abs(imag(xb.kappa))) > kappa_imag_reltol*max(abs(xb.kappa))
        if ds <= 1.01*dsmin
            retry = retry + 1;
            if retry > 3
                haltflag = 5;
                break;
            end
        end
        ds = max(ds/10, dsmin);
        YPred = YOld + ds*YDot;
        k = k + 1;
        continue;
    end
    xa.kappa = real(xa.kappa); xb.kappa = real(xb.kappa);

    if norm(xa.b) < collapse_tol || norm(xb.b) < collapse_tol
        haltflag = 6;
        break;
    end

    alpha = Y(end-1); m = Y(end);
    parameters_a0.problem.alpha = alpha; parameters_a0.problem.mean = m;
    parameters_b0.problem.alpha = alpha; parameters_b0.problem.mean = m;
    E = determineE(xa, parameters_a0);

    AlphaVec(end+1) = alpha; %#ok<AGROW>
    MVec(end+1) = m; %#ok<AGROW>
    EVec(end+1) = E; %#ok<AGROW>
    XaVec(end+1) = xa; %#ok<AGROW>
    XbVec(end+1) = xb; %#ok<AGROW>

    fac = max(0.5, min(2, sqrt(Nopt/max(nits,1))));
    ds = max(dsmin, min(dsmax, fac*ds));

    YOld = Y;
    YDot = YDotNew;
    YPred = Y + ds*YDot;
    k = k + 1;
    if mod(k, 50) == 0
        fprintf('    ... step %d (dir=%+d), alpha=%.6g, m=%.6g, ds=%.3e\n', k, DIR, alpha, m, ds);
        LogProgress('  ... step %d (dir=%+d), alpha=%.6g, m=%.6g, ds=%.3e', k, DIR, alpha, m, ds);
    end
end

if k >= max_steps
    haltflag = 2;
end

end

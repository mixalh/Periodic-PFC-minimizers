function Curve = TraceRealVsUniformCurve(seed, alpha_bound, Options)
%TRACEREALVSUNIFORMCURVE  Traces one real-space-group-vs-uniform-state
%   coexistence boundary (one crossing from FIND_ALL_MINIMUM_CROSSINGS.M
%   with SG_A==-99 or SG_B==-99) by direct continuation of Fa=0, Ea=0
%   (NSOLVE_CONT_REALVSUNIFORM.M) -- the one-phase analogue of
%   TRACECOEXISTENCECURVE.M, needed because the uniform state has E==0
%   identically and no Euler-Lagrange system of its own to pair into the
%   combined two-phase system (see NSOLVE_CONT_REALVSUNIFORM.M's header).
%
%   STEP 1 -- LAND: run NSOLVE_CONT_REALVSUNIFORM.M with m PINNED exactly
%   at the seed's m_star, solving for (xa,alpha).
%   STEP 2 -- TRACE: build a genuine tangent at the landed point, walk
%   both directions via pseudo-arclength continuation (same pattern as
%   TRACECOEXISTENCECURVE.M's LOCAL_FOLLOW_COEXISTENCE, with phase B
%   dropped).
%
%   INPUT
%     seed        - struct: SG, alpha, m_star, sol (sol.x/.parameters --
%                   the REAL phase's warm-start solution; whichever side
%                   of the FIND_ALL_MINIMUM_CROSSINGS.M Result wasn't -99)
%     alpha_bound - [alpha_min, alpha_max], global master-grid bound
%     Options     - same fields as TRACECOEXISTENCECURVE.M (MBound,
%                   MaxStepsPerDirection, KappaImagRelTol, CollapseTol,
%                   ds0Rel, MaxDs, DoDown, DoUp), plus:
%                     .ETarget  0  (the constant this SG's own energy is
%                               pinned to -- see NSOLVE_CONT_REALVSUNIFORM.M's
%                               header. 0 is the genuine uniform-state
%                               boundary; BUILDEQUIENERGYCURVES.M's
%                               FindMaxMSolution.m seeds pass the SG's own
%                               energy at its largest computed m instead,
%                               for SGs whose energy never actually
%                               reaches 0 anywhere computed)
%
%   OUTPUT  Curve struct, SAME field layout as TRACECOEXISTENCECURVE.M's
%           return value (so it can share CoexistenceCurves.mat/the same
%           plotting code) -- SG1 = the real SG, SG2 = -99 (uniform),
%           AllXb left empty (the uniform state has no x to save).
%
%   See also NSOLVE_CONT_REALVSUNIFORM, TRACECOEXISTENCECURVE,
%   BUILDEQUIENERGYCURVES.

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
ETarget              = getopt(Options, 'ETarget', 0);

Curve = struct('SG1', seed.SG, 'SG2', -99, 'type_id', 0, ...
    'AllAlpha', [], 'AllM', [], 'AllE', [], 'AllXa', [], 'AllXb', [], ...
    'LandOK', false, 'haltDown', -1, 'haltUp', -1, ...
    'ParamsTemplateA', [], 'ParamsTemplateB', []);
% ParamsTemplateA/B exist purely so this struct's field set matches
% TRACECOEXISTENCECURVE.M's (needed to concatenate both kinds of curve
% into one CoexistenceCurves array in BUILDEQUIENERGYCURVES.M -- a field-
% set mismatch here is exactly what broke that concatenation before this
% was added). SG2 is -99 (uniform) here, so there is no second phase:
% ParamsTemplateB stays empty; ParamsTemplateA is filled in below, right
% after landing, same convention as TRACECOEXISTENCECURVE.M's own.

x0 = seed.sol.x;
parameters = seed.sol.parameters;
parameters.problem.fixeddomain = false;
parameters.problem.alpha = seed.alpha;

M = numel(x0.b); J = numel(x0.kappa);
ntot = M + J + 2;

%% STEP 1: land exactly at m = m_star
Y0 = [x0.b(:); x0.kappa(:); seed.alpha; seed.m_star];
YDotPin = zeros(ntot, 1); YDotPin(end) = 1;

[Yland, ~, flagLand, resLand] = NSolve_Cont_RealVsUniform(Y0, YDotPin, parameters, M, J, ETarget);

if flagLand ~= 0 || resLand > 1e-9
    fprintf('TraceRealVsUniformCurve: SG(%d,uniform) FAILED TO LAND (flag=%d, res=%.3e) -- skipping.\n', ...
        seed.SG, flagLand, resLand);
    LogProgress('SG(%d,uniform) FAILED TO LAND (flag=%d, res=%.3e) -- skipping.', seed.SG, flagLand, resLand);
    return;
end
Curve.LandOK = true;

x.b = Yland(1:M); x.kappa = Yland(M+(1:J));
alpha0 = Yland(end-1);
m0     = Yland(end);
parameters.problem.alpha = alpha0; parameters.problem.mean = m0;
E0 = determineE(x, parameters);

% Capture BEFORE handing to local_follow_real_vs_uniform (passed by
% value, so PARAMETERS here is never mutated by either walk below) --
% see TRACECOEXISTENCECURVE.M's identical convention/comment.
Curve.ParamsTemplateA = parameters;

%% STEP 2: build the real tangent at the landed point, walk both ways
ds0 = ds0Rel * max(1, abs(alpha0));

if DoDown
    [aDown, mDown, EDown, XDown, haltDown] = local_follow_real_vs_uniform( ...
        x, parameters, M, J, -1, alpha_bound, MBound, ds0, MaxDs, MaxStepsPerDirection, KappaImagRelTol, CollapseTol, ETarget);
else
    aDown = alpha0; mDown = m0; EDown = E0; XDown = x; haltDown = -1;
end
if DoUp
    [aUp, mUp, EUp, XUp, haltUp] = local_follow_real_vs_uniform( ...
        x, parameters, M, J, +1, alpha_bound, MBound, ds0, MaxDs, MaxStepsPerDirection, KappaImagRelTol, CollapseTol, ETarget);
else
    aUp = alpha0; mUp = m0; EUp = E0; XUp = x; haltUp = -1;
end

Curve.AllAlpha = [fliplr(aDown(2:end)), alpha0, aUp(2:end)];
Curve.AllM     = [fliplr(mDown(2:end)), m0,     mUp(2:end)];
Curve.AllE     = [fliplr(EDown(2:end)), E0,     EUp(2:end)];
Curve.AllXa    = [fliplr(XDown(2:end)), x, XUp(2:end)];
Curve.haltDown = haltDown;
Curve.haltUp   = haltUp;

fprintf('SG(%d,uniform): landed OK, traced %d point(s) total (down: %d pt/halt=%d, up: %d pt/halt=%d)\n', ...
    seed.SG, numel(Curve.AllAlpha), numel(aDown), haltDown, numel(aUp), haltUp);
LogProgress('SG(%d,uniform): landed OK, traced %d point(s) total (down: %d pt/halt=%d, up: %d pt/halt=%d)', ...
    seed.SG, numel(Curve.AllAlpha), numel(aDown), haltDown, numel(aUp), haltUp);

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
function [AlphaVec, MVec, EVec, XVec, haltflag] = local_follow_real_vs_uniform( ...
    x0, parameters0, M, J, DIR, alpha_bound, m_bound, ds0, max_ds, max_steps, kappa_imag_reltol, collapse_tol, E_target)
% Pseudo-arclength walk of the one-phase (real-vs-uniform) system,
% direction DIR=+1/-1 -- the single-phase reduction of
% TRACECOEXISTENCECURVE.M's LOCAL_FOLLOW_COEXISTENCE. A collapse to
% x.b==0 here is a LEGITIMATE curve endpoint, not necessarily a failure:
% it means the boundary has run into the bifurcation point itself, where
% this phase and the uniform state genuinely merge.

haltflag = 0;
Nopt = 6;
dsmin = ds0 / 1000;
dsmax = min(1000*ds0, max_ds);
ds = ds0;

n = M + J;
ntot = n + 2;

alpha = parameters0.problem.alpha;
m     = parameters0.problem.mean;
E0 = determineE(x0, parameters0);

AlphaVec = alpha; MVec = m; EVec = E0;
XVec = x0;

%% Initial tangent: solve the (ntot-1)x(ntot-1) block excluding the
%  m-column for d(xa,alpha)/dm, falling back to excluding alpha if that's
%  ill-conditioned.
[~, DFa] = determineDF_Cached(x0, parameters0);
Fa_alpha = AnalyticDFDalpha(x0, parameters0); Fa_m = AnalyticDFDm(x0, parameters0);
Fa0 = determineF_Cached(x0, parameters0);
dEa_dalpha = AnalyticDEDalpha(x0, parameters0); dEa_dm = AnalyticDEDm(x0, parameters0);

Nx_noalpha  = [DFa, Fa_m;     Fa0', dEa_dm];
rhs_noalpha = -[Fa_alpha; dEa_dalpha];
Nx_nom      = [DFa, Fa_alpha; Fa0', dEa_dalpha];
rhs_nom     = -[Fa_m; dEa_dm];

if rcond(Nx_nom) >= rcond(Nx_noalpha)
    v = Nx_nom \ rhs_nom;     % d(xa,alpha)/dm
    raw = [v; 1];             % [dxa;dalpha;dm], dm=1
else
    v = Nx_noalpha \ rhs_noalpha;   % d(xa,m)/dalpha
    raw = [v(1:end-1); 1; v(end)];  % [dxa;dalpha=1;dm]
end
YDot = DIR * raw / norm(raw);

YOld = [x0.b; x0.kappa; alpha; m];
YPred = YOld + ds * YDot;

k = 0;
retry = 0;
% k==0 (the very first step away from the just-landed point) always
% runs regardless of where that point sits relative to alpha_bound -- see
% TRACECOEXISTENCECURVE.M's identical fix/comment for why.
while (k == 0 || (alpha >= alpha_bound(1) && alpha <= alpha_bound(2))) && ...
      m >= m_bound(1) && m <= m_bound(2) && k < max_steps

    [Y, YDotNew, flag, res, nits] = NSolve_Cont_RealVsUniform(YPred, YDot, parameters0, M, J, E_target);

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

    x.b = Y(1:M); x.kappa = Y(M+(1:J));
    if max(abs(imag(x.kappa))) > kappa_imag_reltol*max(abs(x.kappa))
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
    x.kappa = real(x.kappa);

    if norm(x.b) < collapse_tol
        haltflag = 6;
        break;
    end

    alpha = Y(end-1); m = Y(end);
    parameters0.problem.alpha = alpha; parameters0.problem.mean = m;
    E = determineE(x, parameters0);

    AlphaVec(end+1) = alpha; %#ok<AGROW>
    MVec(end+1) = m; %#ok<AGROW>
    EVec(end+1) = E; %#ok<AGROW>
    XVec(end+1) = x; %#ok<AGROW>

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

function C = ProveCrossing(pt, Opts)
%PROVECROSSING  Rigorous change in energy ordering across one phase-
%   boundary point: E_A - E_B is proved positive at a point a short step
%   to one side of the boundary and negative at a point a short step to
%   the other, so by continuity E_A = E_B somewhere between the two points.
%
%   METHOD
%   1. Normal direction: n = grad(E_A - E_B) / |grad(E_A - E_B)| in the
%      (alpha, m) plane at the boundary point, from ANALYTICDEDALPHA.M /
%      ANALYTICDEDM.M (each pattern is a critical point in (b, kappa), so
%      these partials are the total derivatives along its branch). The
%      uniform state (SG -99) has stored energy 0 identically, gradient 0.
%   2. Step h0 = TargetGap / |grad|, clamped to [hMin, min(hMax,
%      hMaxRel*alpha0)], so the predicted gap |E_A - E_B| at each side
%      point is about TargetGap (the alpha-relative cap: near alpha -> 0
%      the whole boundary geometry scales with alpha).
%   3. On each side s = +1, -1 independently, at boundary + s*h*n: Newton
%      (COMPUTEZERO, free kappa) from the boundary point's own solution of
%      each pattern, sanity checks, then PROVESOLUTION (interval arithmetic
%      when Opts.proveOpts.UseIntval). Each proof gives an enclosure
%      [E - rE, E + rE] of the true energy (CHECKSOL / GETENERGY).
%   4. D = E_A - E_B is evaluated in interval arithmetic from the two
%      enclosures (the uniform state: exactly 0). Side sign = +1 if
%      inf(D) > 0, -1 if sup(D) < 0, 0 if the enclosure contains 0.
%      Sign 0 (gap below the proved error bounds): h *= GrowH and redo that
%      side; Newton failure (step left a pattern's existence region):
%      h /= GrowH and redo; at most MaxGrow redos per side. The two sides
%      may end with different h -- the argument only needs one point of
%      each sign.
%   5. Verified iff the two sides have opposite nonzero signs
%      (COMBINECROSSINGSIDES.M).
%
%   C = PROVECROSSING(PT, OPTS)
%   PT fields: alpha0, m0, pair [SGA SGB] (-99 = uniform), kind, curve,
%     idx, xa, pa, xb, pb (warm-start solutions and parameter templates of
%     the two patterns at the boundary point; empty for the uniform state).
%   OPTS fields (defaults): Side [] (both; +1 or -1 proves one side only,
%     as PROVECROSSINGSBATCH.M does, one task per side), TargetGap [1e-6],
%     hMin [1e-7], hMax [2e-3], hMaxRel [0.1], GrowH [4], MaxGrow [2],
%     NewtonTol [1e-10], MaxKappaJumpRel [0.05], proveOpts [struct()]
%     (passed to PROVESOLUTION).
%
%   C fields: alpha0, m0, pair, kind, curve, idx, normal, grad, Sides,
%     status, msg, time. Sides(i): sign_side, h, nTry, alpha, m, A, B,
%     Dlo, Dhi, sign, status ('signed' | 'gap too small' | 'newton failed'
%     | 'proof failed'). .A/.B are phase rows: SG, status, flag, index
%     (Morse), unique, E, rE, Elo, Ehi, K_used, rc, kappa, nF, time.
%     C.status: one side -> that side's status; both -> 'verified' | 'no
%     sign change' | the failing side's status; 'error' on an exception.
%
%   See also PROVECROSSINGSBATCH, COMBINECROSSINGSIDES, PROVESOLUTION.

if nargin < 2, Opts = struct(); end
TargetGap = getopt(Opts, 'TargetGap', 1e-6);
hMin      = getopt(Opts, 'hMin', 1e-7);
hMax      = min(getopt(Opts, 'hMax', 2e-3), getopt(Opts, 'hMaxRel', 0.1) * pt.alpha0);
GrowH     = getopt(Opts, 'GrowH', 4);
MaxGrow   = getopt(Opts, 'MaxGrow', 2);
SideList  = getopt(Opts, 'Side', [+1, -1]);

t0 = tic;
C = struct('alpha0', pt.alpha0, 'm0', pt.m0, 'pair', pt.pair, 'kind', pt.kind, ...
    'curve', pt.curve, 'idx', pt.idx, 'normal', [NaN NaN], 'grad', [NaN NaN], ...
    'Sides', [], 'status', 'error', 'msg', '', 'time', NaN);
try
    gA = local_grad(pt.pair(1), pt.xa, pt.pa, pt.alpha0, pt.m0);
    gB = local_grad(pt.pair(2), pt.xb, pt.pb, pt.alpha0, pt.m0);
    g = gA - gB;
    C.grad = g;
    if ~(norm(g) > 0)
        C.msg = 'zero energy-difference gradient';
        C.time = toc(t0);
        return;
    end
    n = g / norm(g);
    C.normal = n;
    h0 = min(max(TargetGap / norm(g), hMin), hMax);

    for i = 1:numel(SideList)
        S = local_prove_side(SideList(i), pt, n, h0, hMin, hMax, GrowH, MaxGrow, Opts);
        if i == 1, Sides = S; else, Sides(i) = S; end
    end
    C.Sides = Sides;
    if numel(Sides) == 2
        C.status = CombineCrossingSides(Sides(1), Sides(2));
    else
        C.status = Sides(1).status;
    end
catch ME
    C.status = 'error';
    C.msg = ME.message;
end
C.time = toc(t0);
end

%% ========================================================================
function S = local_prove_side(sgn, pt, n, h, hMin, hMax, GrowH, MaxGrow, Opts)
for iTry = 0:MaxGrow
    S = local_side(sgn, pt, n, h, Opts);
    S.h = h;
    S.nTry = iTry;
    st = [S.A, S.B];
    if any(strcmp({st.status}, 'newton failed'))
        S.status = 'newton failed';
        if h <= hMin, return; end
        h = max(h / GrowH, hMin);
    elseif ~all(strcmp({st.status}, 'proved'))
        S.status = 'proof failed';
        return;
    elseif S.sign ~= 0
        S.status = 'signed';
        return;
    else
        S.status = 'gap too small';
        if h >= hMax, return; end
        h = min(h * GrowH, hMax);
    end
end
end

%% ========================================================================
function S = local_side(sgn, pt, n, h, Opts)
alpha = pt.alpha0 + sgn * h * n(1);
m     = pt.m0     + sgn * h * n(2);
A = local_phase(pt.pair(1), pt.xa, pt.pa, alpha, m, Opts);
B = local_phase(pt.pair(2), pt.xb, pt.pb, alpha, m, Opts);
S = struct('sign_side', sgn, 'h', h, 'nTry', 0, 'alpha', alpha, 'm', m, 'A', A, 'B', B, ...
    'Dlo', NaN, 'Dhi', NaN, 'sign', 0, 'status', '');
if strcmp(A.status, 'proved') && strcmp(B.status, 'proved')
    D = local_enclosure(A) - local_enclosure(B);   % interval arithmetic
    S.Dlo = inf(D);
    S.Dhi = sup(D);
    if S.Dlo > 0
        S.sign = 1;
    elseif S.Dhi < 0
        S.sign = -1;
    end
end
end

%% ========================================================================
function E = local_enclosure(P)
if P.SG == -99
    E = intval(0);            % uniform state: stored energy is exactly 0
else
    E = midrad(P.E, P.rE);    % proved: true energy in [E - rE, E + rE]
end
end

%% ========================================================================
function P = local_phase(SG, x, parameters, alpha, m, Opts)
P = struct('SG', SG, 'status', 'error', 'flag', NaN, 'index', NaN, 'unique', false, ...
    'E', NaN, 'rE', NaN, 'Elo', NaN, 'Ehi', NaN, 'K_used', NaN, 'rc', NaN, ...
    'kappa', [], 'nF', NaN, 'time', NaN);
if SG == -99
    P.status = 'proved';
    P.E = 0; P.rE = 0; P.Elo = 0; P.Ehi = 0; P.index = NaN; P.time = 0;
    return;
end
t0 = tic;
NewtonTol = getopt(Opts, 'NewtonTol', 1e-10);
MaxJump   = getopt(Opts, 'MaxKappaJumpRel', 0.05);
proveOpts = getopt(Opts, 'proveOpts', struct());

kappa0 = real(x.kappa);
parameters.problem.fixeddomain = false;
parameters.problem.alpha = alpha;
parameters.problem.mean  = m;
parameters.problem.kappa = x.kappa;

nF = Inf;
for it = 1:3
    [x, parameters] = computezero(x, parameters);
    if ~all(isfinite(x.b)), break; end
    nF = norm(determineF(x, parameters));
    if nF < NewtonTol, break; end
end
P.nF = nF;
if ~(nF < NewtonTol) || max(abs(imag(x.kappa))) > 1e-8 * max(abs(x.kappa)) || ...
        norm(x.b) < 1e-6 || norm(real(x.kappa) - kappa0) / norm(kappa0) > MaxJump
    P.status = 'newton failed';
    P.time = toc(t0);
    return;
end
x.kappa = real(x.kappa);
parameters.problem.kappa = x.kappa;
P.kappa = x.kappa(:)';

[pr, P.K_used] = ProveSolution(x, parameters, proveOpts);
P.flag = pr.flag;
P.index = pr.index;
P.unique = pr.unique;
if pr.success
    P.status = 'proved';
    P.E  = pr.energy;
    P.rE = pr.rsol.energy;
    P.Elo = P.E - P.rE;   % display only; the comparison uses intervals
    P.Ehi = P.E + P.rE;
    rc = pr.rsol.c;
    if isa(rc, 'intval'), rc = sup(rc); end
    P.rc = rc;
else
    P.status = 'proof failed';
end
P.time = toc(t0);
end

%% ========================================================================
function g = local_grad(SG, x, parameters, alpha, m)
if SG == -99
    g = [0 0];
    return;
end
parameters.problem.alpha = alpha;
parameters.problem.mean  = m;
parameters.problem.kappa = x.kappa;
g = [AnalyticDEDalpha(x, parameters), AnalyticDEDm(x, parameters)];
end

%% ========================================================================
function v = getopt(s, name, default)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

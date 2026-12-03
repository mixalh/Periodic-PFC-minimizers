function [Y, YDot, flag, res, n, DG] = NSolve_Cont_Coexistence(YIn, YDot, parameters_a, parameters_b, Ma, Ja, Mb, Jb)
%NSOLVE_CONT_COEXISTENCE  Newton/arclength corrector for the COMBINED
%   two-phase coexistence system: phase A's and phase B's own
%   Euler-Lagrange equations, solved SIMULTANEOUSLY, plus the single
%   extra condition that pins them to the SAME (alpha,m) point where
%   their energies are equal -- i.e. a point directly ON the phase
%   boundary between SG_A and SG_B, found by continuation rather than by
%   interpolating a coarse grid of independently-computed m-sweeps (the
%   old FIND_ALL_MINIMUM_CROSSINGS.M approach, vulnerable to picking the
%   wrong competing branch mid-sweep -- the root cause of the jagged
%   -17/223 interface this whole session chased).
%
%   State  Y = [xa.b; xa.kappa; xb.b; xb.kappa; alpha; m],
%   size   (Ma+Ja) + (Mb+Jb) + 2.
%
%   Residual G(Y) = [ Fa(xa;alpha,m) ;                 (Ma+Ja rows)
%                      Fb(xb;alpha,m) ;                 (Mb+Jb rows)
%                      Ea(xa;alpha,m) - Eb(xb;alpha,m) ; (1 row: coexistence)
%                      (Y-YPred)'*YDot ]                (1 row: arclength)
%   -- square: (Ma+Ja)+(Mb+Jb)+2 equations, same number of unknowns.
%
%   JACOBIAN -- the key simplification that makes this cheap: since
%   DETERMINEF.m IS grad E (see its own header, and e.g.
%   ANALYTICDFDALPHA.M's docs), the coexistence row's derivative with
%   respect to xa is EXACTLY Fa itself (no new code), and w.r.t. xb is
%   -Fb. Only the row's alpha/m columns need new building blocks --
%   ANALYTICDEDALPHA.M/ANALYTICDEDM.M (the energy's OWN partials, a
%   different pair of quantities from ANALYTICDFDALPHA.M/ANALYTICDFDM.M,
%   which give the GRADIENT's partials and are reused unchanged for the
%   Fa=0/Fb=0 rows' alpha/m columns here).
%
%     DG = [ DFa   0     Fa_alpha              Fa_m            ]
%          [ 0     DFb   Fb_alpha              Fb_m            ]
%          [ Fa'  -Fb'   dEa/dalpha-dEb/dalpha  dEa/dm-dEb/dm   ]
%          [        YDot'                                      ]
%
%   USAGE NOTES
%   - To LAND exactly on a point with m PINNED at a prescribed value
%     (no arclength freedom), call with YDot = a unit vector in the m
%     direction ([zeros(Ma+Ja+Mb+Jb+1,1);1]) and YPred = Y0 with
%     Y0(end) set to that m value: the arclength row (Y-YPred)'*YDot
%     then reduces to exactly (m - m_fixed) = 0, pinning m while
%     (xa,xb,alpha) are solved for -- used by
%     LABELENERGYINTERSECTIONTYPES.M/TRACECOEXISTENCECURVE.M to land a
%     precise starting point from a coarse interpolated seed before
%     switching to genuine arclength continuation.
%   - Otherwise (tracing the curve itself), YDot is the previous step's
%     predictor direction exactly as in NSOLVE_CONT_M.M/NSOLVE_CONT_ALPHA.M.
%
%   Both phases' parameters.problem.fixeddomain MUST be false (kappa is
%   solved for, not fixed) -- same convention as every other continuation
%   routine in this pipeline.
%
%   OUTPUT  Y, YDot, flag, res, n -- same conventions as NSOLVE_CONT_M.M
%           (flag==0 and res<=1e-12 on success). DG is the converged
%           iterate's Jacobian (for YDot updates by callers that need it).
%
%   See also ANALYTICDEDALPHA, ANALYTICDEDM, ANALYTICDFDALPHA, ANALYTICDFDM,
%   NSOLVE_CONT_M, NSOLVE_CONT_ALPHA, NSOLVE_CONT_ALPHAMCAP,
%   LABELENERGYINTERSECTIONTYPES, TRACECOEXISTENCECURVE.

Y = YIn;
YPred = YIn;
dY = YPred;

res = 1;
nsteps = 40;
flag = 0;
n = 0;

DGdec = [];

while n <= nsteps && res > 1e-12 && flag == 0
    [G, DG] = RHS(Y, YPred, YDot, parameters_a, parameters_b, Ma, Ja, Mb, Jb);
    DGdec = decomposition(DG, 'lu');
    tt = rcond(DGdec);
    if tt > 1e-16
        dY = -(DGdec\G);
        res = norm(dY);
        Y = Y + dY;
        n = n + 1;
    else
        res = 1;
        flag = 1;
    end
end

if res > 1e-12
    flag = flag + 2;
    res = norm(G);
end

if isnan(res) || max(isnan(dY))
    flag = flag + 4;
    res = Inf;
    Y = YIn;
    YDot = 0*Y;
end

if flag == 0
    v = zeros(numel(Y), 1);
    v(end) = 1;
    YDot = DGdec\v;
end

Y = real(Y);
end

%-------------------------------------------------------
function [G, DG] = RHS(Y, YPred, YDot, parameters_a, parameters_b, Ma, Ja, Mb, Jb)

na = Ma + Ja;
nb = Mb + Jb;

xa.b     = Y(1:Ma);
xa.kappa = Y(Ma+(1:Ja));
xb.b     = Y(na+(1:Mb));
xb.kappa = Y(na+Mb+(1:Jb));
alpha = Y(end-1);
m     = Y(end);

parameters_a.problem.alpha = alpha;
parameters_a.problem.mean  = m;
parameters_b.problem.alpha = alpha;
parameters_b.problem.mean  = m;

Fa = determineF_Cached(xa, parameters_a);
Fb = determineF_Cached(xb, parameters_b);
Ea = determineE(xa, parameters_a);
Eb = determineE(xb, parameters_b);

g_energy = Ea - Eb;
g_arc    = (Y - YPred)'*YDot;

G = [Fa; Fb; g_energy; g_arc];

[~, DFa] = determineDF_Cached(xa, parameters_a);
[~, DFb] = determineDF_Cached(xb, parameters_b);

Fa_alpha = AnalyticDFDalpha(xa, parameters_a);
Fa_m     = AnalyticDFDm(xa, parameters_a);
Fb_alpha = AnalyticDFDalpha(xb, parameters_b);
Fb_m     = AnalyticDFDm(xb, parameters_b);

dEa_dalpha = AnalyticDEDalpha(xa, parameters_a);
dEa_dm     = AnalyticDEDm(xa, parameters_a);
dEb_dalpha = AnalyticDEDalpha(xb, parameters_b);
dEb_dm     = AnalyticDEDm(xb, parameters_b);

ntot = na + nb + 2;
DG = zeros(ntot, ntot);

DG(1:na, 1:na)   = DFa;
DG(1:na, end-1)  = Fa_alpha;
DG(1:na, end)    = Fa_m;

DG(na+(1:nb), na+(1:nb)) = DFb;
DG(na+(1:nb), end-1)     = Fb_alpha;
DG(na+(1:nb), end)       = Fb_m;

DG(na+nb+1, 1:na)       = Fa';
DG(na+nb+1, na+(1:nb))  = -Fb';
DG(na+nb+1, end-1)      = dEa_dalpha - dEb_dalpha;
DG(na+nb+1, end)        = dEa_dm - dEb_dm;

DG(end, :) = YDot';

end

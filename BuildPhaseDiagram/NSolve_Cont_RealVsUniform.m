function [Y, YDot, flag, res, n, DG] = NSolve_Cont_RealVsUniform(YIn, YDot, parameters, M, J, E_target)
%NSOLVE_CONT_REALVSUNIFORM  Newton/arclength corrector for a single real
%   space group's coexistence boundary with the UNIFORM (disordered)
%   state -- i.e. where that phase stops beating the trivial solution.
%
%   The uniform state has E==0 identically (DETERMINEE.m's own
%   normalization -- see ANALYTICDEDALPHA.M/ANALYTICDEDM.M's own
%   uniform-state sanity checks) and a degenerate Euler-Lagrange system
%   (x.b==0 identically, independent of kappa, so its own F is trivially
%   satisfied for ANY alpha/m and carries no information). It therefore
%   does NOT fit NSOLVE_CONT_COEXISTENCE.M's combined two-phase system,
%   which needs BOTH phases to contribute a genuine F=0/dE row -- the
%   uniform side's rows would just be identically zero, making that
%   Jacobian singular. Here the uniform side simply drops out, leaving a
%   much smaller ONE-phase system.
%
%   E_TARGET (optional, default 0): the constant this phase's OWN energy
%   is pinned to. 0 is the genuine uniform-state boundary; a nonzero value
%   instead traces a FIXED-ENERGY reference curve through some other point
%   of interest (e.g. BUILDEQUIENERGYCURVES.M's SG 221/-99, 225/-99 cases,
%   whose energy never actually reaches 0 anywhere computed -- there, this
%   just holds the energy fixed at whatever it was at that SG's own
%   largest computed m, rather than requiring a real crossing with the
%   uniform state that may not exist).
%
%   State  Y = [xa.b; xa.kappa; alpha; m], size (M+J)+2.
%
%   Residual G(Y) = [ Fa(xa;alpha,m) ;              (M+J rows)
%                      Ea(xa;alpha,m) - E_target ;   (1 row: fixed-energy)
%                      (Y-YPred)'*YDot ]              (1 row: arclength)
%
%   DG = [ DFa   Fa_alpha    Fa_m    ]
%        [ Fa'   dEa/dalpha  dEa/dm  ]
%        [         YDot'             ]
%
%   Same landing/tracing usage pattern as NSOLVE_CONT_COEXISTENCE.M (pin m
%   to land exactly on the boundary, reuse the previous tangent to trace).
%
%   OUTPUT  Y, YDot, flag, res, n -- same conventions as NSOLVE_CONT_M.M
%           (flag==0 and res<=1e-12 on success).
%
%   See also ANALYTICDEDALPHA, ANALYTICDEDM, ANALYTICDFDALPHA, ANALYTICDFDM,
%   NSOLVE_CONT_COEXISTENCE, TRACEREALVSUNIFORMCURVE, BUILDEQUIENERGYCURVES.

if nargin < 6 || isempty(E_target)
    E_target = 0;
end

Y = YIn;
YPred = YIn;
dY = YPred;

res = 1;
nsteps = 40;
flag = 0;
n = 0;

DGdec = [];

while n <= nsteps && res > 1e-12 && flag == 0
    [G, DG] = RHS(Y, YPred, YDot, parameters, M, J, E_target);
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
function [G, DG] = RHS(Y, YPred, YDot, parameters, M, J, E_target)

n = M + J;

xa.b     = Y(1:M);
xa.kappa = Y(M+(1:J));
alpha = Y(end-1);
m     = Y(end);

parameters.problem.alpha = alpha;
parameters.problem.mean  = m;

Fa = determineF_Cached(xa, parameters);
Ea = determineE(xa, parameters);

G = [Fa; Ea - E_target; (Y - YPred)'*YDot];

[~, DFa] = determineDF_Cached(xa, parameters);
Fa_alpha = AnalyticDFDalpha(xa, parameters);
Fa_m     = AnalyticDFDm(xa, parameters);
dEa_dalpha = AnalyticDEDalpha(xa, parameters);
dEa_dm     = AnalyticDEDm(xa, parameters);

ntot = n + 2;
DG = zeros(ntot, ntot);

DG(1:n, 1:n)  = DFa;
DG(1:n, end-1) = Fa_alpha;
DG(1:n, end)   = Fa_m;

DG(n+1, 1:n)   = Fa';
DG(n+1, end-1) = dEa_dalpha;
DG(n+1, end)   = dEa_dm;

DG(end, :) = YDot';

end

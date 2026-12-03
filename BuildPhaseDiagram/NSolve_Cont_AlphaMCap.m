function [Y, YDot, flag, res, n, DF, kappa] = NSolve_Cont_AlphaMCap(YIn,YDot, parameters, m_LB, C)
% Companion to NSOLVE_CONT_ALPHA.M / NSOLVE_CONT_M.M: performs Newton
% iterations to find a zero of the problem F=0 along constant-gamma curves
% using arclength continuation, continuing IN ALPHA exactly like
% NSOLVE_CONT_ALPHA.M, but with m NOT held fixed -- instead m rides the
% SAME path MergeUnusualSpheresIntoAlphaBranch.m's hop-chain always
% intended (m = min(m_LB, C*sqrt(alpha)), see M_PATH_FN.M), evaluated
% FRESH from the current alpha at every residual/Jacobian evaluation
% rather than prescribed via a monotonic linspace.
%
% This is the whole point: CheckSphereAlphaArclengthFolds.m (fixed m)
% confirmed genuine folds in alpha exist. A plain parameter continuation
% that steps alpha monotonically (ContinueInParamsPC.m, the hop-chain's
% mechanism) cannot represent alpha reversing at all; letting alpha be
% READ OFF the converged point via arclength, as here, can.
%
% Y = [b; kappa; alpha] -- same extended state as NSOLVE_CONT_ALPHA.M.
% The only difference from that file is the Jacobian's last column: since
% m is now a FUNCTION of alpha (not fixed), the chain rule gives the TOTAL
% derivative dF/dalpha = Falpha + Fm*(dm/dalpha), combining
% ANALYTICDFDALPHA.M and ANALYTICDFDM.M -- both already-derived building
% blocks, reused here rather than re-derived.

Y = YIn;
YPred = YIn;
dY = YPred;

SG=parameters.problem.SG;
groupinfo=symmetrycharacteristics(SG);
J=groupinfo.J;
M=length(Y)-J-1;

res = 1;
nsteps=40;
flag = 0;
n = 0;
k2 = 1;
k1 = 1;
kappa = k1/k2;

DGdec = [];

while n<=nsteps && res > 1e-12 && flag == 0
    [G,DG, DF] = RHS(Y,YPred, YDot, parameters, J, m_LB, C);
    DGdec = decomposition(DG, 'lu');
    tt = rcond(DGdec);
    if tt > 1e-16
        dY = -(DGdec\G);
        res=norm(dY);
        Y = Y + dY;
        n = n + 1;
        k2 = k1;
        k1 = res;
        kappa = 1e-2*sqrt(k2/k1);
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
    res = Inf
    Y = YIn;
    YDot = 0*Y;
end

if flag == 0
    v = [zeros(M+J,1);1];
    YDot = DGdec\v;
end

Y = real(Y);
end

%-------------------------------------------------------
function [G, DG, DF] = RHS(Y,Ypred, Ydot, parameters, J, m_LB, C)
M=length(Y)-J-1;
x.b = Y(1:M);
x.kappa = Y(M+(1:J));
alpha_new = Y(end);
[m_new, dm_dalpha] = m_path_fn(alpha_new, m_LB, C);
parameters.problem.mean  = m_new;
parameters.problem.alpha = alpha_new;

F = determineF_Cached(x,parameters);
g = (Y-Ypred)'*Ydot;
G = [F;g];
[~, DF] = determineDF_Cached(x,parameters);

Falpha = AnalyticDFDalpha(x, parameters);
Fm     = AnalyticDFDm(x, parameters);
Fs     = Falpha + Fm*dm_dalpha;   % total d/dalpha along m=m_path_fn(alpha)
DG = [DF Fs;Ydot'];

end

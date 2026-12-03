function [Y, YDot, flag, res, n, DF, kappa] = NSolve_Cont_M(YIn,YDot, parameters)
% performs Newton iterations to find a zero of the problem F=0 along
% constant gamma curves but using arclength continuation.

% Starting data.
Y = YIn;
YPred = YIn;
dY = YPred;

% problem parameters we need or sizing.
SG=parameters.problem.SG;
groupinfo=symmetrycharacteristics(SG);
J=groupinfo.J;
M=length(Y)-J-1;

% iteration parameters.
res = 1;
nsteps=40;
flag = 0;
n = 0;
k2 = 1;
k1 = 1;
kappa = k1/k2;

DGdec = [];  % LU decomposition of DG from the last accepted iteration;
             % reused below for YDot so it isn't refactored a second time.

while n<=nsteps && res > 1e-12 && flag == 0
    [G,DG, DF] = RHS(Y,YPred, YDot, parameters, J);
    % One LU decomposition serves both the singularity check (rcond) and
    % the Newton solve. Previously these were separate calls -- rcond(DG)
    % then DG\G -- each independently refactoring DG from scratch, i.e.
    % two full O(n^3) factorizations per Newton iteration for one actually
    % needed. decomposition() factors once and caches the factors; both
    % rcond(DGdec) and DGdec\... reuse them (this is its documented
    % purpose, not an approximation -- see MATLAB's decomposition docs).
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
    YDot = DGdec\v;   % reuse the converged step's factorization
end
% YDot(M+(1:J)) = 0; % don't predict in kappa? maybe solves some sizing errors?
% No, without this lots of branches fail!

Y = real(Y);
end

%-------------------------------------------------------
function [G, DG, DF] = RHS(Y,Ypred, Ydot, parameters, J)
% J (independent length scales) is passed in from the caller, which
% already computed it once via symmetrycharacteristics(SG) -- SG doesn't
% change across Newton iterations, so recomputing it here every call
% (as before) was pure repeated work.

M=length(Y)-J-1;
x.b = Y(1:M);
x.kappa = Y(M+(1:J));
parameters.problem.mean = Y(end);
% parameters.sizing.tau = x.kappa;
% parameters.problem.kappa = x.kappa;
% determineF_Cached/determineDF_Cached are local BuildPhaseDiagram copies
% of Base/determineF.m and Base/determineDF.m (Base itself untouched, and
% still used elsewhere) that route their counters() call through
% CachedCounters.m instead of recomputing it fresh -- see CachedCounters.m.
F = determineF_Cached(x,parameters);
g = (Y-Ypred)'*Ydot;
G = [F;g];
[~, DF] = determineDF_Cached(x,parameters);

% Fm = dF/dm. Previously a central finite difference (2 extra full
% nonlinear determineF evaluations every Newton iteration); now analytic
% -- see AnalyticDFDm.m for the derivation and ValidateAnalyticDFDm.m for
% a one-time numerical cross-check against the original finite difference.
Fm = AnalyticDFDm(x, parameters);
DG = [DF Fm;Ydot'];

end
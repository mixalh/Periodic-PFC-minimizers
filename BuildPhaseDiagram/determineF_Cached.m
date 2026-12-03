function [F,Fnonlin] = determineF_Cached(x,parameters)
% Local copy of Base/determineF.m, for use only within the
% BuildPhaseDiagram pseudo-arclength continuation hot path
% (NSolve_Cont_M/ContMPA). Math is identical to Base/determineF.m; the
% only change is that the SG/sizing-dependent counters() output is
% obtained via CachedCounters.m instead of calling counters() (and
% symmetrycharacteristics()) fresh on every call -- see CachedCounters.m
% for why that's safe and worthwhile here.
%
% Base/determineF.m itself is untouched and still used everywhere else in
% the codebase; keep this file in sync with it by hand if that ever
% changes.
%
% determines F(x)
% where x.b contains the symmetry reduced variables
% and x.kappa contains the domain variables (if they are variables)
% Fnonlin contains the all nonvanishing terms of the convolution polynomial
% (essentially the nonlinear part of the problem)
% Ordering is F=[F_b; F_kappa=H]

% initializations
b=x.b;
if ~parameters.problem.fixeddomain
    kappa=x.kappa;
else
    kappa=parameters.problem.kappa;
end

N = parameters.sizing.N;

[~,~,~,~,Deltakj,~,kredball,symmetry,groupinfo] = CachedCounters(parameters.sizing,parameters.problem);
J = groupinfo.J;
orbit = groupinfo.order./symmetry.stabilizer;

NN=2*N+1;
c=reducedtofull(b,parameters.sizing,parameters.problem);

cflipped=c(NN(1):-1:1,NN(2):-1:1,NN(3):-1:1);
Deltak=reshape(reshape(Deltakj,[],J)*kappa,2*N+1);
[Lambda,P1]=parameters.problem.linear(Deltak,parameters.problem);

% nonlinear part
nonlinearity=parameters.problem.nonlinearity;
order=parameters.problem.ordernonlinearity;
[nonl,Fnonlin]=convpolynomialtensor(c,nonlinearity,order,parameters);

F=Lambda.*c + nonl;
% renormalization with the order of the group orbit
F=orbit(kredball).*F(kredball);

if ~parameters.problem.fixeddomain
    % append optimal domain size equations
    H=altzeros([J,1],b(1));
    for j=1:J
        H(j)=sum(P1.*Deltakj(:,:,:,j).*c.*cflipped,'all')/2;
    end
    F=[F;H];
end

end

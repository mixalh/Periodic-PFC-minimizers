function Sol = ExtendinK(Sol, Kstep)

if ~exist('Kmax','var') || isempty(Kstep)
    Kstep = 1;
end

x = Sol.x;
parameters = Sol.parameters;
parameters.problem.fixeddomain = 1;
parameters.problem.kappa = x.kappa;
for i=1:Kstep
    c = reducedtofull(x.b,parameters.sizing, parameters.problem);
    parameters.sizing.K = parameters.sizing.K + 1;
    N = findtensorsize(parameters.sizing.K,parameters.sizing.tau,parameters.problem.SG);
    parameters.sizing.N = N;
    c = settensorsize(c,N);
    b = fulltoreduced(c,parameters.sizing, parameters.problem);
    x.b = b;
    x.kappa = parameters.problem.kappa;
    [x,parameters] = computezeroNUMERIC(x,parameters);
end
parameters.problem.fixeddomain = 0;
x.kappa = parameters.problem.kappa;
[x,parameters] = computezero(x,parameters);

Sol.x = x;
Sol.parameters = parameters;
end
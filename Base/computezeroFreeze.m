function [xN, parsN] = computezeroFreeze(x,pars)

pars.problem.fixeddomain = 1;
[xN, parsN] = computezeroNUMERIC(x,pars);
parsN.problem.fixeddomain = 0;
xN.kappa = x.kappa;
[xN, parsN] = computezeroNUMERIC(xN,parsN);
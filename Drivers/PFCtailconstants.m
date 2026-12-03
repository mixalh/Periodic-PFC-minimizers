function [Kmin,C0,C1,D0,D1,D2] = PFCtailconstants(parameters,parextra)
% Returns the constants needed for the tail estimates 
% in the Phase Field Crystal problem

r1=parextra;

% minimal K value
alpha=parameters.problem.alpha;
yP=1+sqrt(max(alpha,0));
Kmin=altsup(sqrt(yP/(1-r1)));

% constants involved in the tail estimates
K = parameters.proof.K;
nu = parameters.proof.nu;
alpha = parameters.problem.alpha;

PK2 = parameters.problem.linear(K^2,parameters.problem);

% Constants controling tail behaviour of the linear part P
C0 = 1/PK2;
if K^2>1-alpha
   C1 = 2*(1+r1)*K^4/PK2;
else
   C1 = 2*(1+r1)*(1-1/alpha);
end

if exist('intval','file') && isintval(nu) 
    exp1 = exp(intval(1));
else
    exp1 = exp(1);
end

% Constants controling P^[i] Delta_k^i nu^{-2|k|} for i=0,1,2
if ~(K > 2/log(nu))
    D2 = 32/(exp1*log(nu))^4;
else
    D2 = 2*K^4/(nu.^(2*K));  
end

D1 = (1+r1)*D2;

D0 = (1+r1)^2*D2/2 + max(-1-alpha,0)/nu.^(2*K);

end


function [E, nu] = determineE(x,parameters)
% determines E(x) 
% where x.b contains the symmetry reduced variables
% and x.kappa contains the domain parameters (variables only if the domain is not fixed)

% initializations
b=x.b;
kappa=x.kappa;

SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
N = parameters.sizing.N;  
      
[~,~,~,~,Deltakj] = counters(parameters.sizing,parameters.problem);

NN=2*N+1;
c=reducedtofull(b,parameters.sizing,parameters.problem);

% compute nonquadratic part of the energy
Enonquadratic=parameters.problem.Enonlinearity;
order=parameters.problem.ordernonlinearity;
zerocomponent=true;
E2=convpolynomialtensor(c,Enonquadratic,order+1,parameters,zerocomponent);
E2=real(E2);    

% now the quadratic part
cflipped=c(NN(1):-1:1,NN(2):-1:1,NN(3):-1:1);
Deltak=reshape(reshape(Deltakj,[],J)*kappa,NN);
Lambda=parameters.problem.linear(Deltak,parameters.problem); 
E1=real(sum(Lambda.*c.*cflipped,'all')/2);

if parameters.problem.fixedmean
    % normalize so that E(m)=0
    m=parameters.problem.mean;
    E2=E2-Enonquadratic(m,parameters);
    E1=E1-parameters.problem.linear(0,parameters.problem)*m^2/2;
end

% total energy
E=E1+E2;

% 2-norm
nu = real(sum(c(Deltak > 0).*cflipped(Deltak>0),'all'));
end


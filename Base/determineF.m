function [F,Fnonlin] = determineF(x,parameters)
% determines F(x) 
% where x.b contains the symmetry reduced variables
% and x.kappa contains the domain parameters (variables only if the domain is not fixed)
% Fnonlin contains the all nonvanishing terms of the convolution polynomial
% (essentially the nonlinear part of the problem)
% Ordering is F=[F_b; F_kappa=H]

% initializations
b=x.b;
kappa=x.kappa;

SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
N = parameters.sizing.N;  
    
[~,~,~,~,Deltakj,~,kredball,symmetry] = counters(parameters.sizing,parameters.problem);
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


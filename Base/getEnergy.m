function [Energy,rE] = getEnergy(x,rmin,normDnonl,parameters)
% computes the energy and determines a rigorous error bound

SG=parameters.problem.SG;
N=parameters.proof.N;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;

% initialization
b=x.b;
kappa=x.kappa;
M=length(b);
hr.b=rmin.b;
if ~parameters.problem.fixeddomain
    hr.kappa=rmin.kappa;
else
    hr.kappa=0;
end
if exist('intval','file') && isintval(b(1))
    hr.b=intval(hr.b);
    hr.kappa=intval(hr.kappa);
end

parsizing.tau=parameters.proof.kappabar;
parsizing.K=parameters.proof.K;
parsizing.N=N;
[~,~,~,knorm,Deltakj,symredball,kredball,symmetry] = counters(parsizing,parameters.problem);

% number of elements in group orbit    
orbit = groupinfo.order./symmetry.stabilizer; 
orbitred=orbit(kredball);
% weights
weights=parameters.proof.nu.^knorm;
weightsred=weights(kredball);
X0weights=orbitred.*weightsred;

Deltak=reshape(reshape(Deltakj,[],J)*kappa,2*N+1);

% manipulate the full tensor
c=reducedtofull(b,parsizing,parameters.problem);
normc=sum(abs(c(symredball)).*weights(symredball));
NN=(size(c)-1)/2;
NN(length(NN)+1:3)=0;
cflipped=c(2*NN(1)+1:-1:1,2*NN(2)+1:-1:1,2*NN(3)+1:-1:1);
bminus=cflipped(kredball);

Dk=Deltak(kredball);
Dkj=altzeros([M,J],b(1));
for j=1:J
    Deltakj0=Deltakj(:,:,:,j);
    Dkj(:,j)=Deltakj0(kredball);
end

if exist('intval','file') && isintval(c(1))
    % intermediate point in mean value theorem properly evaluated with intervals
    interval1hr1star=1+infsup(-altsup(hr.kappa),altsup(hr.kappa));
    kappaball=kappa*interval1hr1star;
    Deltakinterval=reshape(reshape(Deltakj,[],J)*kappaball,2*N+1);
else
    % nonrigorous mean value bound computation without intervals
    Deltak1=reshape(reshape(Deltakj,[],J)*kappa*(1+hr.kappa),2*N+1);
    Deltak2=reshape(reshape(Deltakj,[],J)*kappa*(1-hr.kappa),2*N+1);
    Deltakinterval=max(Deltak1,Deltak2);
end

% constants for the tail bounds
[P0,P1,P2]=parameters.problem.linear(Deltakinterval(kredball),parameters.problem);
P0=abs(P0);
P1=abs(P1);
P2=abs(P2);
[~,~,~,D0,D1,D2]=parameters.problem.tailestimates(parameters,hr.kappa);

% compute the (truncated) energy of the numerical approximation
parameters.sizing=parameters.proof;
parameters.sizing.tau=parameters.proof.kappabar;
E=determineE(x,parameters);
E=real(E);

if exist('intval','file') && isintval(b(1))
    % output value is a float
    Energy=altsup(mid(E));
    % true truncated energy (of numerical approx) deviates from the float
    rE0=altsup(abs(E-Energy));
else
    Energy=E;
    rE0=0;
end

% compute the rigorous error bound taking into account
% that the true solution is not the numerically computed approximation

if ~parameters.problem.fixeddomain

    %%% DkappaDkappaE

    Psi(1)=sum(P2.*Dk.^2.*orbitred.*abs(b).*abs(bminus))*hr.kappa^2/2;

    Psi(2)=max(P2.*Dk.^2.*abs(b)./weightsred)*hr.kappa^2*hr.b;

    Phi3a=max(P2.*Dk.^2.*orbitred./X0weights.^2);
    Psi(3)=max(Phi3a,D2)*hr.kappa^2*hr.b^2/2;

    %%% 2*DkappaDcE

    Psi(4)=2*max(P1.*Dk.*abs(bminus)./weightsred)*hr.kappa*hr.b;

    Psi(5)=2*max(max(P1.*Dk.*orbitred./X0weights.^2),D1)*hr.kappa*hr.b^2;

end

%%% DcDcE

Phi6a=max(P0.*orbitred./X0weights.^2);
Psi(6)=max(D0,Phi6a)*hr.b^2;

Psi(7)=hr.b^2*normDnonl;
Psi(8)=hr.b^3*parameters.problem.abstermD2nonlinearity(normc+hr.b,parameters);

% add all error bounds together

% Taylor: the error is at most half of max|E''|
rE=altsup(sum(Psi)/2+rE0);

end

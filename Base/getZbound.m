function [Z,normDnonl] = getZbound(x,A,parameters)
% computes the Z bound
% Z.b(1) contains the bound on the b-derivative of the b-part
% Z.b(2) contains the bound on the kappa-derivative of the b-part
% Z.kappa(1) contains the bound on the b-derivative of the kappa-part
% Z.kappa(2) contains the bound on the kappa-derivative of the kappa-part
% (if the domain size is fixed only Z.b(1) is returned)

% initialization
kappabar=parameters.proof.kappabar;
SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;

b=x.b;
M=length(b);
ix.b=1:M;
if ~parameters.problem.fixeddomain
    ix.kappa=M+1:M+J;
else
    ix.kappa=[];
end

% compute DF (in parts)
parameters.sizing=parameters.proof;
parameters.sizing.tau=parameters.proof.kappabar;
DFparts=determineDF(x,parameters);
DF0=DFparts.linear;

% reduce size of tensors
order=parameters.problem.ordernonlinearity;
[Dnonl,KDnonl]=reducesize(DFparts.nonlinear,order-1,parameters);

% compute size of indices needed
parsizing.tau=parameters.proof.kappabar;
Ki=max(KDnonl,parameters.proof.Kin);
parsizing.K=Ki;
Ni=findtensorsize(parsizing.K,parsizing.tau,SG);
parsizing.N=Ni;

[~,~,~,knorm,~,ksymball,kredball,symmetry] = counters(parsizing,parameters.problem);

% number of elements in group orbit                                    
orbit = groupinfo.order./symmetry.stabilizer; 
% weights
weights=parameters.proof.nu.^knorm;
X0weights=orbit.*weights;
% small (premultiplied by A) 
% settensorsize returns doubles; >0 turns the embedded mask back into logical
kredballsmall = settensorsize(parameters.proof.S,Ni) > 0;
if nnz(kredballsmall)~=M
    error('number of modes in S differs from the number of b variables');
end
if ~all(kredball(kredballsmall))
    error('S is not contained in the reduced set of the larger box');
end

if ~parameters.problem.fixeddomain
    % derivatives with respect to kappa
    ADkappaF0 = A*DF0(:,ix.kappa);
    % pi_kappa (I-A DF) pi_kappa
    Qkappa=eye(length(ix.kappa))- ADkappaF0(ix.kappa,:);
    % pi_b (I-A DF) pi_kappa
    Qb=-ADkappaF0(ix.b,:);
    % norms
    Z.kappa(2)=max((abs(Qkappa)*kappabar)./kappabar); 
    Z.b(2)=normCJX0(Qb,kappabar,X0weights(kredballsmall));
end

% tail bound on the convolution part (the linear part vanishes)
[~,C0]=parameters.problem.tailestimates(parameters,parameters.proof.rstar.kappa);
Dnonl=settensorsize(Dnonl,Ni);  
normDnonl=sum(abs(Dnonl(ksymball)).*weights(ksymball));  
Vtail=C0*normDnonl;
disp(['The Z tail bound is ',num2str(altsup(Vtail))]);

% bound on finite part
[V]=getZboundnonlinear(DF0,Dnonl,KDnonl,A,parameters);

if ~parameters.problem.fixeddomain
    Z.kappa(1)=V(2);    
end
Z.b(1)=max([V(1),Vtail]);

end

function Qnorm=normCJX0(Q,kappabar,weights)
% norm for operators from CJ to X0 (l^infty to l^1)

J=length(kappabar);
epsilon=zeros(J,2^(J-1));
for i=0:2^(J-1)-1  % by linearity need to check only half the corner points
    i0=i;
    for j=J-1:-1:0
        ij=floor(i0/2^j);  
        i0=mod(i0,2^j);
        epsilon(j+1,i+1)=1-2*ij;
    end
end
Qnorm=0;
for i=1:2^(J-1)
    Qnorm=max(Qnorm,weights.'*abs(Q*(epsilon(:,i).*kappabar)));
end

end

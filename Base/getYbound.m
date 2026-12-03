function Y = getYbound(x,A,parameters)
% computes the Y bound
% Y.b contains the bound on the b-part
% Y.kappa contains the bound on the kappa-part
% (if the domain size is not fixed)

% initialization
kappabar=parameters.proof.kappabar;
SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;

b=x.b;
M=length(b);
ix.b=1:M;
ix.kappa=M+1:M+J;

% compute F
parameters.sizing=parameters.proof;
parameters.sizing.tau=parameters.proof.kappabar;
[F,Fnonlin]=determineF(x,parameters);

% reduce size of tensors
order=parameters.problem.ordernonlinearity;
[nonl,Knonl]=reducesize(Fnonlin,order,parameters);

% compute size of indices needed
parsizing.tau=parameters.proof.kappabar;
Ki=max(Knonl,parameters.proof.Kin);
parsizing.K=Ki;
Ni=findtensorsize(parsizing.K,parsizing.tau,SG);
parsizing.N=Ni;

[~,~,~,knorm,Deltakj,~,kredball,symmetry] = ...
                                        counters(parsizing,parameters.problem);

% number of elements in group orbit                                    
orbit = groupinfo.order./symmetry.stabilizer; 
% weights
X0weights=orbit.*parameters.proof.nu.^knorm;
% small (premultiplied by A) and large (the tail)
% settensorsize returns doubles; >0 turns the embedded mask back into logical
kredballsmall = settensorsize(parameters.proof.S,Ni) > 0;
if nnz(kredballsmall)~=M
    error('number of modes in S differs from the number of b variables');
end
if ~all(kredball(kredballsmall))
    error('S is not contained in the reduced set of the larger box');
end
kredballlarge = (kredball & ~kredballsmall);

% the diagonal
Deltak=reshape(reshape(Deltakj,[],J)*kappabar,2*Ni+1);
P0=parameters.problem.linear(Deltak,parameters.problem); 

% finite part
res=A*F;
resb=res(ix.b); 
Yb=abs(resb).*X0weights(kredballsmall);

% tail part
nonl=settensorsize(nonl,Ni);
resbtail=nonl(kredballlarge)./P0(kredballlarge);
Ybtail=abs(resbtail).*X0weights(kredballlarge);

% total bound
Y.b=sum(Yb)+sum(Ybtail);

if ~parameters.problem.fixeddomain
    % bound corresponding to kappa
    ix.kappa=M+1:M+J;
    reskappa=res(ix.kappa);
    Y.kappa=max(abs(reskappa)./kappabar);
end

end

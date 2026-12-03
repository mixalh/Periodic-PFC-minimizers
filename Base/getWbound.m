function W = getWbound(x,A,parameters)
% computes the W bound
% W.b and W.kappa are both 2x2 matrices
% ordering is: 
% || pi_b [D_jT(x+y) - D_jT(x)] || <=  sum_k W.b(j,k) ||y.k||
% || pi_kappa[D_jT(x+y) - D_jT(x)] || <=  sum_k W.kappa(j,k) ||y.k||
% where j,k=1 corresponds to b and j,k=2 corresponds to kappa
% If the domain size if fixed, only W.b(1,1) is returned.

% initialization
kappabar=parameters.proof.kappabar;
SG=parameters.problem.SG;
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

N=parameters.proof.N;
rstar=parameters.proof.rstar;

% identify the relevant parts of abs(A)
Abb=abs(A(ix.b,ix.b));
Akk=abs(A(ix.kappa,ix.kappa));
Abk=abs(A(ix.b,ix.kappa));
Akb=abs(A(ix.kappa,ix.b));

parsizing.tau=kappabar;
parsizing.K=parameters.proof.K;
parsizing.N=N;
[~,~,~,knorm,Deltakj,symredball,kredball,symmetry] = ...
                    counters(parsizing,parameters.problem);

% number of elements in group orbit   
orbit = groupinfo.order./symmetry.stabilizer; 
orbitred=orbit(kredball);
%weights
weights=parameters.proof.nu.^knorm;
weightsred=weights(kredball);
X0weights=orbitred.*weightsred;

Deltak=reshape(reshape(Deltakj,[],J)*kappabar,2*N+1);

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
    intervalrstarkappa=1+infsup(-altsup(rstar.kappa),altsup(rstar.kappa));
    kappaball=kappabar*intervalrstarkappa;
    Deltakinterval=reshape(reshape(Deltakj,[],J)*kappaball,2*N+1);
else
    % nonrigorous mean value bound computation without intervals
    Deltakplus=reshape(reshape(Deltakj,[],J)*kappabar*(1+rstar.kappa),2*N+1);
    Deltakminus=reshape(reshape(Deltakj,[],J)*kappabar*(1-rstar.kappa),2*N+1);
    Deltakinterval=max(Deltakplus,Deltakminus);
end

% constants for the tail bounds
[~,P1,P2,P3]=parameters.problem.linear(Deltakinterval(kredball),parameters.problem);
P1=abs(P1);
P2=abs(P2);
P3=abs(P3);
[~,C0,C1,~,D1,D2]=parameters.problem.tailestimates(parameters,rstar.kappa);

% constants defined in the paper, needed in some of the bounds
% (U1j and U2j are only used for variable domain size)
U1jk=P1.*Dkj.*orbitred./(X0weights.^2);
U2jk=P2.*Dk.*Dkj.*orbitred./(X0weights.^2);
U1j=max(max(U1jk).',D1./kappabar);
U2j=max(max(U2jk).',D2./kappabar)/2;

% W.b(1,1) bound, which is called W^[2]_22 in the paper
normestimate=parameters.problem.abstermD2nonlinearity(normc+rstar.b,parameters);
AbbGamma=Abb.*orbitred';
W.b(1,1)=normestimate*max(max(X0weights'*AbbGamma./X0weights'),C0);

if ~parameters.problem.fixeddomain
    
    % additional term in the W.b(1,1) bound (due to coupling via A)
    % this is called W^[2]_22 in the paper
    W.b(1,1)=W.b(1,1)+sum((Abk*U1j).*X0weights);
    
    AkbGamma=Akb.*orbitred';
    normAkb=max(X0weights'.\AkbGamma./kappabar,[],'all'); 
    % this is called W^[1]_22 in the paper
    W.kappa(1,1)=max(Akk*U1j./kappabar)+normestimate*normAkb;

    % W(2,2) bound
    R1j=altzeros([J,1],b(1));
    for j=1:J
        R1j(j)=sum(P3.*Dkj(:,j).*Dk.^2.*orbitred.*abs(b).*abs(bminus),'all')/2;
    end    
    tR1k=P2.*Dk.^2.*orbitred.*abs(b);

    % this is called W^[1]_11 in the paper
    W.kappa(2,2)=max((Akk*R1j+Akb*tR1k)./kappabar);
    % this is called W^[2]_11 in the paper
    W.b(2,2)=sum((Abk*R1j+Abb*tR1k).*X0weights);

    % W(1,2) bound
    R2j=altzeros([J,1],b(1));
    for j=1:J
       R2j(j)=max(P2.*Dkj(:,j).*Dk.*abs(bminus)./weightsred);
    end
    tR2k=P1.*Dk./weightsred;

    % this is called W^[1]_21 in the paper
    W.kappa(1,2)=max((Akk*R2j+Akb*tR2k)./kappabar);
    % this is called W^[2]_21 in the paper
    W.b(1,2)=sum((Abk*R2j+Abb*tR2k).*X0weights)+C1;

    % W(2,1) bound
    R3j=altzeros([J,1],b(1));
    for j=1:J
       R3j(j)=max(P2.*Dkj(:,j).*Dk.*abs(bminus)./weightsred);
    end
    tR3k=P1.*Dk./weightsred;

    % this is called W^[1]_12 in the paper
    W.kappa(2,1)=max((Akk*(R3j+rstar.b*U2j)+Akb*tR3k)./kappabar);
    % this is called W^[2]_12 in the paper
    W.b(2,1)=sum((Abk*(R3j+rstar.b*U2j)+Abb*tR3k).*X0weights)+C1;
end

end


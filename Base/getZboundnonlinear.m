function V = getZboundnonlinear(DF0,Dnonl,KDnonl,A,parameters)
% computes the finite part of the Z1 bound for the b-derivative
% (mainly the convolution bound)
% V(1) contain the bound on the b-part
% V(2) contain the bound on the kappa-part

% initialization
kappabar=parameters.proof.kappabar;
SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;

% compute size of indices needed
% largest knorm (upper bound) of the modes in A; can exceed K by rounding,
% since the ball of radius K contains all k with inf(knorm)<=sup(K)
Ksmallmax=parameters.proof.Kin*altones([1,1],kappabar(1));
% rows: modes of A plus twice the band width of the convolution-derivative
% (columns reach Ksmallmax+KDnonl, their nonzero rows another KDnonl)
KKD=altsup(Ksmallmax+2*KDnonl); 
NKKD=findtensorsize(KKD,kappabar,SG);
parsizing.K=KKD;
parsizing.N=NKKD;
parsizing.tau=kappabar;

[kx,ky,kz,knorm,~,~,kredball,symmetry] = ...
                                 counters(parsizing,parameters.problem);
  
% number of elements in group orbit                                 
orbit= groupinfo.order./symmetry.stabilizer; 
% weights
weights=orbit.*parameters.proof.nu.^knorm;
% small gets premultiplied by A
% settensorsize returns doubles; >0 turns the embedded mask back into logical
kredballsmall = settensorsize(parameters.proof.S,NKKD) > 0;
orbsmall=orbit(kredballsmall);
% tail gets multiplied by diagonal
kredtail = (kredball & ~kredballsmall);

finiteweights = weights(kredballsmall);
tailweights = weights(kredtail);

indexkfinite=symmetry.index(kredballsmall);
indexktail=symmetry.index(kredtail);

ksymindexsmall=(1:length(find(kredballsmall)))';
smallindex=zeros(2*NKKD+1);
smallindex(kredballsmall)=ksymindexsmall;

M=length(find(kredballsmall));
ix.b=1:M;
if ~parameters.problem.fixeddomain
    ix.kappa=M+1:M+J;
else
    ix.kappa=[];
end
if nnz(kredballsmall)~=size(A,1)-length(ix.kappa)
    error('number of modes in S differs from the number of b variables');
end
if ~all(kredball(kredballsmall))
    error('S is not contained in the reduced set of the larger box');
end

% pre-multiplication of linear part of the derivative by A
ADbF0 = A*DF0(:,ix.b);
AkDbF0 = ADbF0(ix.kappa,:);
AbDbF0 = ADbF0(ix.b,:)-eye(M); % opposite sign from paper

% will need to apply A to vectors which are premultiplied with the weights
% derived from the number of elements in the group orbit
AkDbos=A(ix.kappa,ix.b).*orbsmall'; 
AbDbos=A(ix.b,ix.b).*orbsmall';

% diagonal tail
Lambda=parameters.problem.linear(knorm(kredball).^2,parameters.problem);
Atail=1./Lambda(indexktail);

% counters needed for linear indexing
NDnonl=(size(Dnonl)-1)/2;
NDnonl(length(NDnonl)+1:3)=0;
NDND(1)=2*NDnonl(1)+1;
NDND(2)=NDND(1)*(2*NDnonl(2)+1);

kxredball=kx(kredball);
kyredball=ky(kredball);
kzredball=kz(kredball); 

% columns beyond Ksmallmax+KDnonl have no rows in A and are bounded by Vtail in getZbound
findkredball=find(kredball & altinf(knorm)<=altsup(Ksmallmax+KDnonl));
% number of columns that need to be considered
ncolumns=length(findkredball);
Vb=altzeros([ncolumns,1],Dnonl(1));
if ~parameters.problem.fixeddomain
    Vkappa=altzeros([ncolumns,1],Dnonl(1));
end
zerocolumn=altzeros([nnz(kredball),1],Dnonl(1));

% workaround to make parfor work with intlab
if exist('intval','file') && isintval(Dnonl(1))
    workaroundintlabparfor(6);
end

% for jcounter=1:ncolumns   % not necessarily better when doing MANY proofs! 
parfor jcounter=1:ncolumns
    % parallelized loop
    j=findkredball(jcounter);
    columnj=zerocolumn;
    if mod(jcounter,100)==0
         % just an indication of progress; parfor loop not serially executed 
         disp(['step ',int2str(jcounter),' out of ',int2str(ncolumns)]);             
    end    
    for n=find(symmetry.index==symmetry.index(j))'
        % uses shift property of convolution property
        sx=kxredball-kx(n);
        sy=kyredball-ky(n);
        sz=kzredball-kz(n);
        nND=(abs(sx)<=NDnonl(1) & abs(sy)<=NDnonl(2) & abs(sz)<=NDnonl(3));
        % turn tensor indexing into linear indexing
        % so that the entire j-th column of values corresponding to
        % symmetry reduced indices can be extracted from the tensor Dnonl
        iND=NDnonl(1)+1+sx(nND)+NDND(1)*(NDnonl(2)+sy(nND))+NDND(2)*(NDnonl(3)+sz(nND));
        % add to the column with factor symfactor(j)=\tilde{\alpha}(jj,j)
        columnj(nND)=columnj(nND) + symmetry.factor(n)*Dnonl(iND);
    end
    DPsi=columnj;
    smallDPsi=DPsi(indexkfinite);
    largeDPsi=DPsi(indexktail);
    AtailDPsi=Atail.*largeDPsi;
    Vnormtail=sum(abs(AtailDPsi).*tailweights);
    if kredballsmall(j)
        % need to take into account linear terms
        smallindexj=smallindex(j);
        Uterm=AkDbF0(:,smallindexj)+AkDbos*smallDPsi;
        Vtermfinite=AbDbF0(:,smallindexj)+AbDbos*smallDPsi;
    else
        % no linear terms, just the convolution part
        Uterm=AkDbos*smallDPsi;
        Vtermfinite=AbDbos*smallDPsi;
    end
    weightj=weights(j);
    if ~parameters.problem.fixeddomain
       % kappa-part
       Unorm=max(abs(Uterm)./kappabar); 
       Vkappaj=Unorm/weightj;
    else
       Vkappaj=0;
    end
    % assigned outside the if: parfor cannot collect an intval output assigned inside an if (INTLAB's numel is always 1)
    Vkappa(jcounter)=Vkappaj;
    % b-part
    Vnormfinite=sum(abs(Vtermfinite).*finiteweights);
    Vb(jcounter)=(Vnormfinite+Vnormtail)/weightj;
end

% maximum over the columns
V=max(Vb);
if ~parameters.problem.fixeddomain
    V=[V,max(Vkappa)];
end

end

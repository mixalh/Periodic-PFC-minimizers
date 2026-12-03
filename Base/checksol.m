function [success,rsol,energy,index,unique,bounds, flag]=checksol(y,parameters)
% Takes the approximate solution y and problem parameters and 
% attempts to prove a solution closeby exists
% If y consists of intervals all computations will be rigorously verified
% using interval arithmetic in Intlab 
% (otherwise it is based on floating point arithmetic)
% Here y.c contains the Fourier coefficients in tensor format;
% it is assumed to be conjugate symmetric
% And y.kappa contains the (real) domain parameters (variables only if the domain is not fixed)
%
% If the radii polynomial is negative for some positive r, 
% then success=1 and rsol are the succesfull radii 
% In particular rsol.c is the error bound on the profile
% and rsol.kappa is the error bound on the domain size, if these are variables
%
% Additionally:
% 1. energy contains the approximate energy of the solution 
%    (the guaranteed error bound is in rsol.E
% 2. index contains the verified Morse index (NaN if verification is not succesfull)
% 3. unique (true/false) indicates whether uniqueness in the ball is guaranteed
% 4. bounds contains some additional data about the bounds (for saving) 
%    from which the radii polynomials have been built 
% 5. flag: 0 success, 1 DF singular, 2 no positive rmin found,
%    3 rmin not smaller than rstar
%
% If the method is unsuccesfull then success=0 and rsol=NaN

if ~isfield(parameters.problem,'mixedterm')
    parameters.problem.mixedterm=false;
end

% some initialization
flag = 0;
c=y.c; % the profile in tensor form
SG =parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J=groupinfo.J;
if strcmp(groupinfo.type,'oblique')
    disp('No variations taken over angles')
end

kappa=y.kappa;
if ~parameters.problem.fixeddomain
    rsol.kappa=NaN;
else
    parameters.proof.rstar.kappa=0;
end
if any(altsup(abs(imag(kappa)))>0)
    error('kappa must be real');
end

success=false;
unique=false;
rsol.c=NaN;
rsol.energy=NaN;
parameters.proof.kappabar=kappa;

% turn all data into intervals if c is intval
if exist('intval','file') && isintval(c(1))
    disp('Including interval arithmetic')
    kappa=intval(kappa);
    parameters.proof.kappabar=intval(parameters.proof.kappabar);
    parameters.proof.K=intval(parameters.proof.K);
    parameters.proof.nu=intval(parameters.proof.nu);
    parameters.proof.rstar.b=intval(parameters.proof.rstar.b);
    parameters.proof.rstar.kappa=intval(parameters.proof.rstar.kappa);
    if parameters.problem.fixedmean
        parameters.problem.mean=intval(parameters.problem.mean);
    end
    for j=1:length(parameters.problem.parnames)
        parameters.problem.(parameters.problem.parnames{j})=intval(parameters.problem.(parameters.problem.parnames{j}));
    end
else
    disp('No intervals yet');
end

rstar=parameters.proof.rstar;
if ~(rstar.kappa<1)
    error('rstar.kappa must be less than 1');
end

K=parameters.proof.K;

% specific problem dependent restrictions
Kmin1=parameters.problem.tailestimates(parameters,rstar.kappa);
% all modes of the numerical solution needs to have |k| \leq K
Kmin2=maxknorm(c,1,parameters);
Kmin=max(Kmin1,Kmin2);
if ~(K>Kmin)
    K=Kmin*(1+eps);
    if exist('intval','file') && isintval(c(1))
      K=intval(K);
    end
    parameters.proof.K=K;
    disp(['Increased K to about ',num2str(altsup(K)),' to fit the input']);
end
N=findtensorsize(K,kappa,SG);
parameters.proof.N=N;
parsizing.tau=parameters.proof.kappabar;
parsizing.K=parameters.proof.K;
parsizing.N=N;

% get the necessary counters
[kx,ky,kz,knorm,~,~,kredball,symmetry] = counters(parsizing,parameters.problem);
parameters.proof.S = kredball;
parameters.proof.Kin = altsup(max(knorm(kredball)));
symindex = symmetry.index; % Phi
symfactor = symmetry.factor; % tildealpha

% it is assumed the input is conjugate symmetric
% c=(c+conj(c(2*N(1)+1:-1:1,2*N(2)+1:-1:1,2*N(3)+1:-1:1)))/2;
% reduce to symmetry reduced variables
c1=settensorsize(c,N);
b0=fulltoreduced(c1,parsizing,parameters.problem);
% setup for making A equivariant under conjugate symmetry
minkx=N(1)+1-kx(kredball);
minky=N(2)+1-ky(kredball);
minkz=N(3)+1-kz(kredball);
minlinear=minkx+(2*N(1)+1)*(minky-1)+(2*N(1)+1)*(2*N(2)+1)*(minkz-1);
minindex=symindex(minlinear);
% phi(k)=tildealpha(Phi(-k),-k)
phi=symfactor(minlinear);
Jkflip=sparse(symindex(kredball),minindex,phi);
% the exact Jkflip is symmetric: the enclosures of (i,j) and (j,i) must overlap
if exist('intval','file') && isintval(Jkflip)
    Jsym=all(abs(mid(Jkflip)-mid(Jkflip.'))<=rad(Jkflip)+rad(Jkflip.'),'all');
else
    Jsym=isequal(Jkflip,Jkflip.');
end
if ~Jsym
    error('Jkflip is not symmetric');
end
% make the enclosure symmetric too
Jkflip=(Jkflip+Jkflip.')/2;
% make the centre exactly conjugate symmetric
b0=(b0+conj(Jkflip*b0))/2;
c0=reducedtofull(b0,parsizing,parameters.problem);
weights=parameters.proof.nu.^knorm;
% compute deficieny if c was not quite G-invariant and conjugate symmetric
rdeficiency=sum(abs(c1-c0).*weights,'all');
nonzero=altsup(abs(c0))>0;
% Nc: per direction, the half-size of the box that contains the support of c0
if any(nonzero,'all')
    parameters.proof.Nc=max([abs(kx(nonzero)),abs(ky(nonzero)),abs(kz(nonzero))],[],1);
else
    parameters.proof.Nc=[0 0 0];
end

% set up computation for numerical DF (to determine A)
parafloat.sizing.tau=altsup(parameters.proof.kappabar);
parafloat.sizing.K=altsup(parameters.proof.K);
parafloat.sizing.N=parameters.proof.N;
parafloat.problem=parameters.problem;
if parameters.problem.fixedmean
    parafloat.problem.mean=altsup(parafloat.problem.mean);
end
for j=1:length(parameters.problem.parnames)
    % turns parameter values into floating point numbers
    parafloat.problem.(parameters.problem.parnames{j})=altsup(parafloat.problem.(parameters.problem.parnames{j}));
end
parafloat.problem.SG=parameters.problem.SG;
% float K: largest float norm over kredball, so that all of kredball is in the float set
[~,~,~,knormfloat] = counters(parafloat.sizing,parafloat.problem);
parafloat.sizing.K=max(knormfloat(kredball));
% float set (contains kredball, possibly a few extra modes near K)
[~,~,~,~,~,~,kredfloat] = counters(parafloat.sizing,parafloat.problem);
% position in the float set of each mode of kredball
floatindex=zeros(2*N+1);
floatindex(kredfloat)=(1:length(find(kredfloat)))';
ixfloat=floatindex(kredball);

M=length(b0);
% set up indexing
ix.b=1:M;
if ~parameters.problem.fixeddomain
    ix.kappa=M+1:M+J;
else
    ix.kappa=[];
end
x.b=b0;
% float variables on the float set; the extra modes are zero
xfloat.b=zeros(length(find(kredfloat)),1);
xfloat.b(ixfloat)=altmid(b0);
x.kappa=kappa;
if exist('intval','file') && isintval(x.kappa)
    kappaequal=isequal(inf(x.kappa),inf(parameters.proof.kappabar)) && isequal(sup(x.kappa),sup(parameters.proof.kappabar));
else
    kappaequal=isequal(x.kappa,parameters.proof.kappabar);
end
if ~kappaequal
    error('x.kappa and proof.kappabar differ');
end
xfloat.kappa=altsup(kappa);

% determine A
disp(['the dimension of b is ',int2str(length(b0))]);
[~,DF]=determineDF(xfloat,parafloat);
% restrict DF to kredball (and kappa), in the order of kredball
ixDF=[ixfloat; length(find(kredfloat))+(1:length(ix.kappa))'];
DF=DF(ixDF,ixDF);
DF=(DF+DF')/2;
tt = rcond(DF);
if tt < 1e-14
    disp('DF singular');
    disp('The proof failed');
    flag = 1;
    energy=NaN;
    index=NaN;
    bounds=NaN;
    return;
end
    
A=inv(DF);
A=(A+A')/2; % make A selfadjoint
disp(['norm of A is ',num2str(norm(A,1))]);
sizeA=size(A,1);
disp(['the dimension of A is ',int2str(sizeA)]);

% Now the interval arithmetic computations start
if exist('intval','file') && isintval(c(1))
    A=intval(A);    
end

for j=ix.kappa
    Jkflip(j,j)=1;  
end
if exist('intval','file') && isintval(Jkflip)
    Jsym=isequal(inf(Jkflip),inf(Jkflip.')) && isequal(sup(Jkflip),sup(Jkflip.'));
else
    Jsym=isequal(Jkflip,Jkflip.');
end
if ~Jsym
    error('Jkflip is not symmetric');
end
% make A conjugacy equivariant; this conserves self-adjointness
A=(A+conj(Jkflip)*conj(A)*Jkflip)/2;
normIAF=(norm(eye(size(A))-A*DF,1));
if normIAF<1
    disp(['A is invertible: norm(I-ADF) is ',num2str(altsup(normIAF))]);
else
    error(['A may not be invertible: norm(I-ADF) is ',num2str(altsup(normIAF))]);
end

% get the Y bound
% ordering is: [b-bound; kappa-bound]
Y=getYbound(x,A,parameters);
YY=Y.b;
if ~parameters.problem.fixeddomain
    YY=[YY;Y.kappa]; 
end
disp('The Y-bound:')
disp(num2str(altsup(YY)));    

% get the Z bound
% ordering is: [D_b T_b , D_kappa T_b ; D_b T_kappa , D_kappa T_kappa]
[Z,normDnonl]=getZbound(x,A,parameters);
ZZ=Z.b;
if ~parameters.problem.fixeddomain
    ZZ=[ZZ;Z.kappa];  
end
disp('The Z-bound:');
disp(num2str(altsup(ZZ)));  

% get the W bound
% ordering is: ||D_jT_i(x+y) - D_jT_i(x)|| <=  sum_k W(i,j,k) ||y_k||
% where i,j,k=1 corresponds to b and i,j,k=2 corresponds to kappa
W=getWbound(x,A,parameters);
WW=W.b;
if ~parameters.problem.fixeddomain
    WW=[reshape(W.b,[1,2,2]);reshape(W.kappa,[1,2,2])];
end
disp('The W-bound:');
disp(num2str(altsup(WW)));    

% find a point where the radii polynomials are negative
[rminvec,p]=polynomialsnegative(YY,ZZ,WW);
rstarvec=rstar.b;
rmin.b=rminvec(1);
if ~parameters.problem.fixeddomain && ~any(isnan(rminvec))
    rstarvec=[rstarvec;rstar.kappa];
    rmin.kappa=rminvec(2);
end

if any(isnan(rminvec)) || ~all(rminvec>0)
    % failure :-(
    disp('Failed due not finding a positive rmin');
    flag = 2;
elseif all(rminvec <= rstarvec)
    % success :-)
    success=true;  
    rmindef=rminvec;
    rmindef(1)=altsup(rmindef(1)+rdeficiency); 
    runique=rmindef;
    runique(1)=altsup(runique(1)+rdeficiency);
    punique=p(runique);
    punique=punique(length(rminvec)+1:end);
    if all(punique<0) && all(runique<=rstarvec)
        % contraction on the ball of radius rmin+2*rdeficiency around c0
        % (the G-invariant and conjugate symmetric projection of the input), which contains the ball
        % of radius rsol.c=rmin+rdeficiency around the input y.c
        unique=true;
    end    
    rsol.c=rmindef(1); 
    if ~parameters.problem.fixeddomain
        rsol.kappa=rmindef(2);  
    end
else
    % failure :-(
    disp('Failed due to rmin not being smaller than rstar');
    flag = 3;
    disp(['rmin  = [' ,num2str(rminvec'),' ]']); 
    disp(['rstar = [' ,num2str(altsup(rstarvec')),' ]']); 
end


if success 
    disp('The proof was successfull: there is a solution');
    disp(['The validation radius for c is ',num2str(rsol.c)]);
    if ~parameters.problem.fixeddomain
        disp(['The validation radius for kappa is ',num2str(rsol.kappa)]);
    end
    if ~unique            
        disp('But uniqueness is not guaranteed.')
    end
    
    %%%%%%%%%%%%%%%%%%%%  Energy  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [energy,rsol.energy] = getEnergy(x,rmin,normDnonl,parameters);
    disp(['The energy is ',num2str(energy)]);
    disp(['with error bound ',num2str(rsol.energy)]);

    %%%%%%%%%%%%%%%%%%%%  Morse index  %%%%%%%%%%%%%%%%%%%%%%%%
    if ~isfield(parameters.proof,'morse') || ~isfield(parameters.proof.morse,'N')
        parameters.proof.morse.N=size(A,1);
    end
    if isfield(parameters.proof.morse,'skip') && parameters.proof.morse.skip
        % Morse index deferred: optionally save A so that it can be computed
        % in a separate step (a crash there then cannot lose this proof)
        index = NaN;
        if isfield(parameters.proof.morse,'dump') && ~isempty(parameters.proof.morse.dump)
            MorseN = parameters.proof.morse.N; %#ok<NASGU>
            save(parameters.proof.morse.dump, 'A', 'MorseN', '-v7.3');
            disp(['The Morse index was skipped; matrix saved to ',parameters.proof.morse.dump]);
        else
            disp('The Morse index was skipped.');
        end
    else
        index = morseindex(A,parameters.proof.morse.N);
        if ~isnan(index)
            disp(['The Morse index is ',int2str(index)]);
        else
            disp('The Morse index could not be determined.');
        end
    end
    
    if exist('intval','file') && isintval(c(1))
        disp('Interval arithmetic has been used');
    else
        disp('NO interval arithmetic was used');
    end
else
    disp('The proof failed');
    energy=NaN;
    index=NaN;
end 

% storing some bounds

bounds.rmin=rmin;
bounds.Y=Y;
bounds.Z=Z;
bounds.W=W;

end




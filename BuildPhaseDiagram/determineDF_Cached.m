function [DFparts,DF] = determineDF_Cached(x,parameters)
% Local copy of Base/determineDF.m, for use only within the
% BuildPhaseDiagram pseudo-arclength continuation hot path
% (NSolve_Cont_M/ContMPA). Math is identical to Base/determineDF.m; the
% only change is that the SG/sizing-dependent counters() output is
% obtained via CachedCounters.m instead of calling counters() (and
% symmetrycharacteristics()) fresh on every call -- see CachedCounters.m
% for why that's safe and worthwhile here.
%
% Base/determineDF.m itself is untouched and still used everywhere else
% in the codebase; keep this file in sync with it by hand if that ever
% changes.
%
% determines the derivative DF(x)
% where x.b contains the symmetry reduced variables
% and x.kappa contains the domain variables (if they are variables)
%
% DFparts contains separately some of the linear and nonlinear parts
% of the derivative (useful in the Z bound)
%
% In case the domain size is not fixedm, the ordering of DF is
% [D_b F_b , D_b F_kappa ; D_kappa F_b , D_kappa F_kappa]

%initialization
b=x.b;
if ~parameters.problem.fixeddomain
    kappa=x.kappa;
else
    kappa=parameters.problem.kappa;
end

N = parameters.sizing.N;

[kx,ky,kz,knorm,Deltakj,ksymball,kredball,symmetry,groupinfo] = ...
                    CachedCounters(parameters.sizing,parameters.problem);
J = groupinfo.J;

symindex = symmetry.index; % Phi
symfactor = symmetry.factor; % tildealpha
orbit = groupinfo.order./symmetry.stabilizer; % length of group orbit
orbitred = orbit(kredball);

NN=2*N+1;
c=reducedtofull(b,parameters.sizing,parameters.problem);
cflipped=c(NN(1):-1:1,NN(2):-1:1,NN(3):-1:1);

Deltak=reshape(reshape(Deltakj,[],J)*kappa,2*N+1);
[Lambda,P1,P2]=parameters.problem.linear(Deltak,parameters.problem);

M=length(find(kredball));

% nonlinear part
D1nonlinearity=parameters.problem.D1nonlinearity;
order=parameters.problem.ordernonlinearity;
[~,fullDF]=convpolynomialtensor(c,D1nonlinearity,order-1,parameters);
DFparts.nonlinear = fullDF;

% linear part
DFparts.linear = orbitred.*diag(Lambda(kredball));

if ~parameters.problem.fixeddomain
    % derivatives related to optimal domain size
    DFFDkappa=altzeros([M,J],b(1));
    DHDb=altzeros([J,M],b(1));
    for j=1:J
        Dkj=Deltakj(:,:,:,j);
        % D_kappa F_b
        DFFDkappa(:,j)=P1(kredball).*Dkj(kredball).*b;
        % D_b F_kappa
        DHDb(j,:)=(P1(kredball).*Dkj(kredball).*orbit(kredball).*cflipped(kredball)).';
    end

    % D_kappa F_kappa
    DHDkappa=altzeros([J,J],b(1));
    for j=1:J
        Dkj=Deltakj(:,:,:,j);
        for jj=1:J
            Dkjj=Deltakj(:,:,:,jj);
            DHDkappa(j,jj) = sum(P2(kredball).*Dkj(kredball).*Dkjj(kredball)...
                               .*orbit(kredball).*cflipped(kredball).*b)/2;
        end
    end

    % complete linear part
    DFparts.linear = [DFparts.linear ,  orbitred.*DFFDkappa;
                      DHDb           ,  DHDkappa  ];
end

if nargout>1
    % compute full nonlinear term
    % initialize
    JF=altzeros([M,M],b(1));
    Sc=2*N+1;
    Sx0=Sc(1)+kx(kredball);
    Sy0=Sc(2)+ky(kredball)-1;
    Sz0=Sc(3)+kz(kredball)-1;
    My=2*(order-1)*N(1)+1;
    Mz=(2*(order-1)*N(1)+1)*(2*(order-1)*N(2)+1);
    % determine the derivative of nonlinearity
    for n=find(ksymball & knorm>0)'
        kn=symindex(n);
        % uses shift property of convolution property
        Sx=Sx0-kx(n);
        Sy=Sy0-ky(n);
        Sz=Sz0-kz(n);
        % Sx+My*Sy+Mz*Sz turns tensor indexing into linear indexing
        % so that the entire kj-th column of values corresponding to
        % symmetry reduced indices can be extracted from the tensor fullDF
        JF(:,kn)=JF(:,kn)+symfactor(n)*fullDF(Sx+My*Sy+Mz*Sz);
    end

    % put it all together
    DF=DFparts.linear;
    DF(1:M,1:M)=DF(1:M,1:M)+orbitred.*JF;

end


end

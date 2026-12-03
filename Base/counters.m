function [kx,ky,kz,knorm,Deltakj,ksymball,kredball,symmetry,ksmallballs] = counters(parsizing,parproblem,Ksmall)
% produces commonly used counters and index variables
%
% parsizing contains 
% parsizing.N, namely the size of the tensors
% parsizing.K
% parsizing.tau
% The latter two are the parameters used to determine which fourier indices
% are in the ball of radius K: 
% |k|_tau <= K, where K=parindex.K and tau=parindex.tau
% In practice, parsizing may be parameters.proof or parameters.numerics
%
% Deltakj = Delta_k^j 
% knorm = |k|_tau = sqrt(Deltakj*tau) with the product interpreted as in the paper
%
% ksymball contains all nonzero elements within the ball of radius K in Z_sym
% kredball contains all symmetry reduced elements (i.e. in Z) within the ball of radius K 
%          i.e. the ones in ksymball that are also in the fundamental domain
%
% symmetry consists of
% symmetry.stabilizer : contains the orders of the stabilizer subgroup (for indices in Z_sym)
% symmetry.factor     : contains the values of \tilde{\alpha}(Phi(k),k) for indices k in Z_sym
%                       where Phi(k) is the unique in Z that is in the G-orbit of k
% symmetry.index      : for each index it tells us the (unique) element of Z in its orbit
%
% Additional smaller balls may be requested via the vector Ksmall 
% which will then be returned in ksmallballs

N = parsizing.N;
K = parsizing.K;
tau = parsizing.tau;
SG = parproblem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
type = groupinfo.type;

[kx,ky,kz]=ndgrid(-N(1):N(1),-N(2):N(2),-N(3):N(3));

Deltakj=determinedeltakj(N,K,J,type,kx,ky,kz);

knorm = sqrt(reshape(reshape(Deltakj,[],J)*tau,2*N+1));

if nargout>5
% only continue with symmetries if needed 

    kball = (altinf(knorm) <= altsup(K)); 

    kfund = symmetryfundamentaldomain(kx,ky,kz,SG); % choose fundamental domain
    kfundball = kfund & kball; 
    
    % phases such as (-1)^(1/2) and (-1)^(1/3) are not guaranteed exact in floating point,
    % so interval runs use cintval(-1) for all groups
    if exist('intval','file') && isintval(tau(1))
        symmetrizedksym=symmetrize(kfundball,SG,cintval(-1));
        roundstabilizer=round(abs(mid(symmetrizedksym)));
        if all(sup(abs(abs(symmetrizedksym)-roundstabilizer))<1)
            % rounding error under control
            symmetry.stabilizer=roundstabilizer;
        else
            error('Rounding error due to roots of unity too large for good indexing')
        end
    else
        % no interval arithmetic; simply round
        symmetrizedksym=symmetrize(kfundball,SG);
        symmetry.stabilizer=round(abs(symmetrizedksym));
    end 
    
    % identify which are the symmetry indices
    ksymball=symmetry.stabilizer > 0; 
    kredball = ksymball & kfundball;
    if parproblem.fixedmean
        % remove k=0 as a variable
        kredball = kredball & (kx.^2+ky.^2+kz.^2 > 0) ;
    end
    
    symmetry.stabilizer(symmetry.stabilizer==0)=-1; % prevents division by zero 
    % symmetry.factor = tildealpha keeps track of prefactors (see paper)
    symmetry.factor=reshape(symmetrizedksym(:)./symmetry.stabilizer(:),size(symmetrizedksym));

    ksymindexsymball=(1:length(find(kredball)))';
    ksymindex=zeros(2*N+1);
    ksymindex(kredball)=ksymindexsymball;
    % symmetry.index = Phi
    % keeps track of to which of the group orbits
    % (which are indexed by the symmetry reduced indices in ksymball)
    % elements in ksmall belong 
    symmetry.index=symmetrize(ksymindex,SG,1)./symmetry.stabilizer;

    if exist('Ksmall','var')
        % store smaller balls
        ksmallballs=zeros([2*N+1,length(Ksmall)]);
        for i=1:length(Ksmall)
            ksmallballs(:,:,:,i)= (altinf(knorm) <= altsup(Ksmall(i)));
        end
    end

end
end

function Deltakj=determinedeltakj(N,K,J,type,kx,ky,kz)
% computes Deltakj
    
Deltakj=altzeros([2*N+1,J],K);
if strcmp(type,'ortho') || strcmp(type,'oblique')
    Deltakj(:,:,:,1)=kx.^2;
    if J>=2
        Deltakj(:,:,:,2)=ky.^2;
        if J==3
            Deltakj(:,:,:,3)=kz.^2;
        end
    end
elseif strcmp(type,'tetra')
    Deltakj(:,:,:,1)=kx.^2+ky.^2;
    if J==2
        Deltakj(:,:,:,2)=kz.^2;
    end
elseif strcmp(type,'cubic')
    Deltakj(:,:,:,1)=kx.^2+ky.^2+kz.^2;
elseif strcmp(type,'hex') || strcmp(type,'tri')
    Deltakj(:,:,:,1)=kx.^2+kx.*ky+ky.^2; %in accordance with the paper
    if J==2
        Deltakj(:,:,:,2)=kz.^2;
    end
end
end

function c = reducedtofull(b,parsizing,parproblem)
% converts a vector of symmetry variables to a full tensor.
%
% parsizing contains the parameters used to determine which fourier indices
% are sufficiently small (|k|_tau <= K), where 
% K=parsizing.K and tau=parsizing.tau 
% In practice, parsizing may be taken from parameters.proof or parameters.numerics
% depending on how b was created
%
% The output tensor has size N=parsizing.N

SG=parproblem.SG;
[~,~,~,~,~,~,kredball,symmetry] = counters(parsizing,parproblem);

N=parsizing.N;
c=altzeros(2*N+1,b(1));
c(kredball)=b;

% (-1)^(1/2) and (-1)^(1/3) are not guaranteed exact in floating point;
% cintval(-1) makes the phases intervals, so that sigma(b) is enclosed
if exist('intval','file') && isintval(b(1))
    c=symmetrize(c,SG,cintval(-1));
else
    c=symmetrize(c,SG);
end
c=reshape(c(:)./symmetry.stabilizer(:),size(c));
if parproblem.fixedmean
    c(N(1)+1,N(2)+1,N(3)+1)=parproblem.mean;
end

end


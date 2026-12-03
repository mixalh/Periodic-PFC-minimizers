function maxK = maxknorm(c,power,parameters)
% determines K such that all nonzero elements of c or 
% c^power fit within its radius.
% If c is empty or power > 1 then a slight overestimate is used 
% based on the size stored in parameters.proof.Nc

groupinfo = symmetrycharacteristics(parameters.problem.SG);
J = groupinfo.J;
kappabar=parameters.proof.kappabar;
parsizing.K=parameters.proof.K; 
parsizing.tau=parameters.proof.kappabar;

if ~isempty(c) && power==1
    parsizing.N=(size(c)-1)/2;
    parsizing.N(length(parsizing.N)+1:3)=0;
    [~,~,~,knorm]=counters(parsizing,parameters.problem);
else
    parsizing.N=parameters.proof.Nc;
    N=parameters.proof.Nc;
    [~,~,~,knorm,Deltakj,~,kredball]=counters(parsizing,parameters.problem);
end    
    

if ~isempty(c) && power==1
    % consider the nonvanishing elements only
    nonzero = ~(c==0);
    maxK = altsup(max(knorm(nonzero)));
else
    % take into account power>1 
    Deltak = reshape(reshape(power^2*Deltakj,[],J)*kappabar,2*N+1);
    maxK = altsup(max(sqrt(Deltak(kredball))));    
end

% if c==0 we do not want maxK=[]
if isempty(maxK)
    maxK=0;
end

end

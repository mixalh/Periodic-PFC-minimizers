function b = fulltoreduced(c,parsizing,parproblem)
% converts a full tensor to a vector of symmetry variables
% parsizing contains the parameters used to determine which fourier indices
% are in the ball of radius K: |k|_tau <= K

[~,~,~,~,~,~,kredball] = counters(parsizing,parproblem);
b=c(kredball);
 
end
 

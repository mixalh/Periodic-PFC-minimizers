function [cout,maxK]=reducesize(cin,order,parameters)
% reduces the size of a tensor by removing vanishing parts
% and puts to 0 the spurious elements that are known to vanish.
% cin is assumed to represents c^order (or a polynomial of this order)
% where c is the numerically computed approximated solution.
% It also returns the maximal norm of the nonvanishing fourier indices.

N=parameters.proof.Nc;
Nout=order*N;

maxK=maxknorm([],order,parameters);

parsizing.tau=parameters.proof.kappabar;
parsizing.N=Nout;
parsizing.K=maxK;

[~,~,~,~,~,ksymball] = counters(parsizing,parameters.problem);

% reduce tensor size
cout=settensorsize(cin,Nout);
% set to zero those elements which, a priori, are known to vanish
cout(~ksymball)=0;

end

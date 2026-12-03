function [P0,P1,P2,P3]=PFCsymbol(y,parametersproblem)
% Returns the "symbol" of the linear (in the profile) part of
% the Phase Field Crystal problem
% as well as its first, second and third derivative

alpha=parametersproblem.alpha;
sz=size(y);
y=y(:);

P0=y.^2-2*y+1-alpha;
P0=reshape(P0,sz);

% first derivative
if nargout>1
    P1=2*y-2;
    P1=reshape(P1,sz);
end

% second derivative
if nargout>2
    P2=2*altones(size(y));
    P2=reshape(P2,sz);
end

% third derivative
if nargout>3
    P3=altzeros(size(y));
%    P3(yzero)=0;  % taking care of division by zero
    P3=reshape(P3,sz);
end    
     
end


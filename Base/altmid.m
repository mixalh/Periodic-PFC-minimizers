function y=altmid(x)
% takes mid of interval input
% does nothing for double input

if isempty(x) 
    y=[];
elseif exist('intval','file') && isintval(x(1))
    y=mid(x);
else
    y=x;
end

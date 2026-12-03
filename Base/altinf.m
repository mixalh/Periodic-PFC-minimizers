function y=altinf(x)
% takes inf of interval input
% does nothing for double input

if isempty(x) 
    y=[];
elseif exist('intval','file') && isintval(x(1))
    y=inf(x);
else
    y=x;
end

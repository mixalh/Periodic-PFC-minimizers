function z = altones(n,intvaltest)
% Z = altzeros(N,INTVALTEST)
% produces a tensor of ones of double or interval type
% depending on the type of INTVALTEST
% You must (really: must) bracket the dimensions in N, i.e. 
% altzeros([3,4],intval('3.1'))
% The default is no intervals (Z is of type double if INTVALTEST is not provided)

if length(n)==1
  disp('please check code; possible problem in altzeros; you have to bracket dimensions')
end

z = ones(n);
if exist('intvaltest','var') && exist('intval','file') && isintval(intvaltest(1))
  z=intval(z);
end

return


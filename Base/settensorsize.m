function cout = settensorsize(cin,N)
% sets the size of the tensor to N
% pads with zeros in dimensions that are too small
% truncates in dimensions that are too large 


M = (size(cin)-1)/2;
M(length(M)+1:3) = 0;

L = max(N,M)+1;

clarge = altzeros(2*L-1,cin(1));
clarge(L(1)+(-M(1):M(1)),L(2)+(-M(2):M(2)),L(3)+(-M(3):M(3))) = cin;
cout = clarge(L(1)+(-N(1):N(1)),L(2)+(-N(2):N(2)),L(3)+(-N(3):N(3)));          

end



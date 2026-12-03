function Aout = hextorect(Ain)
% converts a skewed Fourier tensor coming from a pi/3 rotation in (x,y)-plane
% to a rectangular Fourier tensor (nothing happens in the z-direction)
%
%                             [ 0 b 0 ]
%       [ 0 b e ]             [ a 0 e ]
% Ain = [ a d g ]      Aout = [ 0 d 0 ]
%       [ c f 0 ]             [ c 0 g ]
%                             [ 0 f 0 ] 
%
% for the nontrivial components:
% kx_out =  2*kx_in+ky_in 
% ky_out =  ky_in 

M=(size(Ain)-1)/2;
M(length(M)+1:3)=0;

% indices in skewed tensor
[kx,ky]=ndgrid(-M(1):M(1),-M(2):M(2),-M(3):M(3));
indexin = (abs(ky+kx) <= M(1));

% indices in rectangular tensor
Aout=altzeros([4*M(1)+1,2*M(2)+1,2*M(3)+1],Ain(1));
[kx,ky]=ndgrid(-2*M(1):2*M(1),-M(2):M(2),-M(3):M(3));
indexout = (mod(kx+ky,2)==0) & (abs(kx)+abs(ky)<=2*M(1));

Aout(indexout)=Ain(indexin);

end



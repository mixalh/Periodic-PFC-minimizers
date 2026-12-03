function [aout,average] = symmetrize(ain,SG,Q)
% [aout,average]=symmetrize(ain,SG)
% uses group actions to "symmetrize" the tensor ain
% the second output normalizes with the order of the group (averaging)
%
% 1 <= SG <= 230  : 3D space groups (standard numbering)
% -17 <= SG <= -1 : 2D wallpaper groups (-SG gives the standard numbering)
% SG=0 or SG=Inf  : 1D either with reflection (SG=0) or trivial (SG=Inf)
%
% In interval computations use Q=cintval(-1): phases such as
% (-1)^(1/2) and (-1)^(1/3) are not guaranteed exact in floating point,
% so they must enclose the exact roots of unity.
% For some calculations we can compute with Q=1 to avoid complex numbers
% (geometrically this ignores translation).
% The latter option is also useful in debugging scenarios.

if ~exist('Q','var')
    % Q can be set to 1 in certain debugging scenarios
    Q=-1;
end

if exist('intval','file') && isintval(Q)
    % need to divide by 3 carefully
    int3=intval(3);
else
    int3=3;
end

KK=(size(ain)-1)/2;
KK(length(KK)+1:3)=0;

[kx,ky,kz]=ndgrid(-KK(1):KK(1),-KK(2):KK(2),-KK(3):KK(3));
flpX=(2*KK(1)+1:-1:1);
flpY=(2*KK(2)+1:-1:1);
flpZ=(2*KK(3)+1:-1:1);

% The below is coded up following the generators obtained from the Bilbao Crystallography server
% The transformation in physical space represented by 
% matrix C_{Bilbao} and shift vector D_{Bilbao} 
% leads to 
% multiplication by (-1)^(2 <k,D_{Bilbao}>) of the Fourier coefficients
% followed by the transformation (C_{Bilbao}^T)^{-1} on the Fourier indices

if SG == 230
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A7
    aout = atmp;
elseif SG == 229
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A7
    aout = atmp;
elseif SG == 228 %
    atmp = ain; % A1;
    btmp = Q.^((kx+3*ky+2*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,flpY,:); % A2
    btmp = Q.^((3*kx+2*ky+kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky)/2).*atmp;    
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(ky+kz).*atmp; % A7
    atmp = atmp + Q.^(kx+kz).*atmp; % A8
    aout = atmp;
elseif SG == 227 %
    atmp = ain; % A1;
    btmp = Q.^((3*kx+ky+2*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,flpY,:); % A2
    btmp = Q.^((kx+2*ky+3*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky+2*kz)/2).*atmp;    
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(ky+kz).*atmp; % A7
    atmp = atmp + Q.^(kx+kz).*atmp; % A8
    aout = atmp;
elseif SG == 226 %
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(ky+kz).*atmp; % A7
    atmp = atmp + Q.^(kx+kz).*atmp; % A8
    aout = atmp;
elseif SG == 225 %
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    atmp = atmp + Q.^(ky+kz).*atmp; % A7
    atmp = atmp + Q.^(kx+kz).*atmp; % A8
    aout = atmp;
elseif SG == 224
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky).*permute(atmp(:,:,flpZ),[2 1 3]); % A5 
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    aout = atmp;    
elseif SG == 223
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A5 
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    aout = atmp;    
elseif SG == 222
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A5 
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    aout = atmp;    
elseif SG == 221
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + atmp(flpX,flpY,flpZ); % A6 
    aout = atmp;  
elseif SG == 220
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1  
    atmp = atmp + Q.^((kx+ky+kz)/2).*permute(atmp,[2 1 3]); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6 
    aout = atmp;    
elseif SG == 219
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp,[2 1 3]); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7
    aout = atmp; 
elseif SG == 218
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp,[2 1 3]); % A5
    aout = atmp; 
elseif SG == 217
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp,[2 1 3]); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp; 
elseif SG == 216
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp,[2 1 3]); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7
    aout = atmp; 
elseif SG == 215
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp,[2 1 3]); % A5
    aout = atmp; 
elseif SG == 214
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5   
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;     
elseif SG == 213
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5   
    aout = atmp; 
elseif SG == 212
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((kx+3*ky+3*kz)/2).*atmp;
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5   
    aout = atmp; 
elseif SG == 211
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;
elseif SG == 210
    atmp = ain; % A1;
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    btmp = Q.^((3*kx+ky+3*kz)/2).*atmp;
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7    
    aout = atmp; 
elseif SG == 209
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7    
    aout = atmp; 
elseif SG == 208
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A5
    aout = atmp; 
elseif SG == 207
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A5
    aout = atmp; 
elseif SG == 206
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp; 
elseif SG == 205
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp; 
elseif SG == 204
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp; 
elseif SG == 203
    atmp = ain; % A1;
    btmp = Q.^((3*kx+3*ky)/2).*atmp;
    atmp = atmp + btmp(flpX,flpY,:); % A2
    btmp = Q.^((3*kx+3*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7   
    aout = atmp; 
elseif SG == 202
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(ky+kz).*atmp; % A6
    atmp = atmp + Q.^(kx+kz).*atmp; % A7   
    aout = atmp; 
elseif SG == 201
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp; 
elseif SG == 200
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp; 
elseif SG == 199
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp; 
elseif SG == 198
    atmp = ain; % A1;
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    aout = atmp; 
elseif SG == 197
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp; 
elseif SG == 196
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    atmp = atmp + Q.^(ky+kz).*atmp; % A5
    atmp = atmp + Q.^(kx+kz).*atmp; % A6   
    aout = atmp; 
elseif SG == 195
    atmp = ain; % A1;
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + permute(atmp,[2 3 1]) + permute(atmp,[3 1 2]); % A4, A4^3=1
    aout = atmp; 
elseif SG == 194
    atmp = ain; % A1;     
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 193
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,flpZ),[2,1,3]); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 192
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,flpZ),[2,1,3]); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 191
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2,1,3]); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 190
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(:,:,flpZ); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2,1,3]); % A4
    aout = atmp;
elseif SG == 189
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(:,:,flpZ); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2,1,3]); % A4
    aout = atmp;
elseif SG == 188
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(:,:,flpZ); % A3
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 187
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(:,:,flpZ); % A3
    atmp = atmp + permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 186
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 185
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 184
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 183
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp;
elseif SG == 182
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 181
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    btmp = Q.^(2*kz/int3).*atmp; 
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 180
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    btmp = Q.^(4*kz/int3).*atmp; 
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 179
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    btmp = Q.^(4*kz/int3).*atmp; 
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 178
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    btmp = Q.^(2*kz/int3).*atmp; 
    atmp = atmp + permute(btmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 177
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A4
    aout = atmp;
elseif SG == 176
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 175
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 174
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(:,:,flpZ); % A3
    aout = atmp;
elseif SG == 173
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 172
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 171
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 170
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 169
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 168
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == 167
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A5 
    aout = atmp;
elseif SG == 166
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A5    
    aout = atmp;
elseif SG == 165
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 164
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 163
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 162
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(flpX,flpY,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 161
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,:),[2 1 3]); % A3
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A4
    aout = atmp;
elseif SG == 160
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(flpX,flpY,:),[2 1 3]); % A3
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A4 
    aout = atmp;
elseif SG == 159
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(:,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 158
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,flpY,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 157
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 156
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(flpX,flpY,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 155
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A4
    aout = atmp;
elseif SG == 154
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 153
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    btmp = Q.^(2*kz/int3).*atmp;
    atmp = atmp + permute(btmp(flpX,flpY,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 152
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 151
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    btmp = Q.^(4*kz/int3).*atmp;
    atmp = atmp + permute(btmp(flpX,flpY,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 150
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(:,:,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 149
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + permute(atmp(flpX,flpY,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 148
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A4
    aout = atmp;
elseif SG == 147
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    aout = atmp;
elseif SG == 146
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    btmp = Q.^((4*kx+2*ky+2*kz)/int3).*atmp; 
    atmp = atmp + btmp + Q.^((4*kx+2*ky+2*kz)/int3).*btmp; % A3
    aout = atmp;
elseif SG == 145
    atmp = ain; % A1
    btmp = Q.^(4*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(4*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    aout = atmp;
elseif SG == 144
    atmp = ain; % A1
    btmp = Q.^(2*kz/int3).*atmp;
    ctmp = rotate(btmp);
    dtmp = Q.^(2*kz/int3).*ctmp;
    etmp = rotate(dtmp);
    atmp = atmp + ctmp + etmp; % A2, A2^3 = 1
    aout = atmp;
elseif SG == 143
    atmp = ain; % A1
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3 = 1
    aout = atmp;
elseif SG == 142
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((kx+3*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;
elseif SG == 141
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((kx+3*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;
elseif SG == 140
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;
elseif SG == 139
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A6
    aout = atmp;
elseif SG == 138
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx+kz).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 137
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx+kz).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 136
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 135
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 134
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx+kz).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 133
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx+kz).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 132
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 131
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 130
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 129
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 128
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 127
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 126
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 125
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 124
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 123
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    atmp = atmp + atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 122
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    btmp = Q.^((2*kx+3*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 121
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 120
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 119
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 118
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 117
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 116
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 115
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 114
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 113
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 112
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 111
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 110
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((2*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 109
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((2*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5    
    aout = atmp;
elseif SG == 108
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5    
    aout = atmp;
elseif SG == 107
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5    
    aout = atmp;
elseif SG == 106
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 105
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 104
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 103
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 102
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 101
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 100
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 99
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(:,flpY,:); % A4
    aout = atmp;
elseif SG == 98
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((2*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    btmp = Q.^((2*kx+3*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 97
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 96
    atmp = ain; %A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^((2*kx+2*ky+3*kz)/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    btmp = Q.^((2*kx+2*ky+3*kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 95
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(3*kz/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 94
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 93
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 92
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^((2*kx+2*ky+kz)/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    btmp = Q.^((2*kx+2*ky+kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 91
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 90
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2 
    atmp = atmp + Q.^(kx+ky).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 89
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,:,flpZ); % A4
    aout = atmp;
elseif SG == 88
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((3*kx+ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4]
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 87
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,flpZ); % A5
    aout = atmp;
elseif SG == 86
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(ky+kz).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 85
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    btmp = Q.^(kx).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 84
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 83
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 82
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4    
    aout = atmp;
elseif SG == 81
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,flpZ),[2 1 3]); % A3
    aout = atmp;
elseif SG == 80
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,:); % A2
    btmp = Q.^((2*ky+kz)/2).*atmp;
    atmp = atmp + permute(btmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 79
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 78
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(3*kz/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 77
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 76
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz/2).*permute(atmp(flpX,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 75
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2 1 3]); % A3
    aout = atmp;
elseif SG == 74
    atmp = ain; % A1
    atmp = atmp + Q.^(ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 73
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 72
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 71
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A5
    aout = atmp;
elseif SG == 70
    atmp = ain; % A1
    btmp = Q.^(3*(kx+ky)/2).*atmp;
    atmp = atmp + btmp(flpX,flpY,:); % A2
    btmp = Q.^(3*(kx+kz)/2).*atmp;
    atmp = atmp + btmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    atmp = atmp + Q.^(kx+kz).*atmp; % A6
    aout = atmp;
elseif SG == 69
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(ky+kz).*atmp; % A5
    atmp = atmp + Q.^(kx+kz).*atmp; % A6
    aout = atmp;
elseif SG == 68
    atmp = ain; % A1
    atmp = atmp + Q.^(kx).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 67
    atmp = ain; % A1
    atmp = atmp + Q.^(ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 66
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 65
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 64
    atmp = ain; % A1
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 63
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    atmp = atmp + Q.^(kx+ky).*atmp; % A5
    aout = atmp;
elseif SG == 62
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 61
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 60
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 59
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 58
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 57
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 56
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 55
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 54
    atmp = ain; % A1
    atmp = atmp + Q.^(kx).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 53
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 52
    atmp = ain; % A1
    atmp = atmp + Q.^(kx).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 51
    atmp = ain; % A1
    atmp = atmp + Q.^(kx).*atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 50
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 49
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 48
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 47
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + atmp(flpX,flpY,flpZ); % A4
    aout = atmp;
elseif SG == 46
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 45
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 44
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 43
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    btmp = Q.^((kx+ky+kz)/2).*atmp;
    atmp = atmp + btmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    atmp = atmp + Q.^(kx+kz).*atmp; % A5
    aout = atmp;
elseif SG == 42
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    atmp = atmp + Q.^(kx+kz).*atmp; % A5
    aout = atmp;
elseif SG == 41
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 40
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 39
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 38
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 37
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 36
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 35
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(:,flpY,:); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 34
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky+kz).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 33
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 32
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 31
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+kz).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 30
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 29
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 28
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 27
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 26
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 25
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(:,flpY,:); % A3
    aout = atmp;
elseif SG == 24
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 23
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + Q.^(kx+ky+kz).*atmp; % A4
    aout = atmp;
elseif SG == 22
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + Q.^(ky+kz).*atmp; % A4
    atmp = atmp + Q.^(kx+kz).*atmp; % A5    
    aout = atmp;
elseif SG == 21
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 20
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 19
    atmp = ain; % A1
    atmp = atmp + Q.^(kx+kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A3
    aout = atmp;
elseif SG == 18
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,flpZ); % A3
    aout = atmp;
elseif SG == 17
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A3
    aout = atmp;
elseif SG == 16
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,flpZ); % A3
    aout = atmp;
elseif SG == 15
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 14  
    atmp = ain; % A1
    atmp = atmp + Q.^(ky+kz).*atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    aout = atmp;
elseif SG == 13 
    atmp = ain; % A1
    atmp = atmp + Q.^(kz).*atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    aout = atmp;
elseif SG == 12  
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == 11  
    atmp = ain; % A1
    atmp = atmp + Q.^(ky).*atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    aout = atmp;
elseif SG == 10  
    atmp = ain; % A1
    atmp = atmp + atmp(flpX,:,flpZ); % A2
    atmp = atmp + atmp(flpX,flpY,flpZ); % A3
    aout = atmp;
elseif SG == 9  
    atmp = ain; % A1    
    atmp = atmp + Q.^(kz).*atmp(:,flpY,:); % A2 
    atmp = atmp + Q.^(kx+ky).*atmp; % A3    
    aout = atmp;
elseif SG == 8  
    atmp = ain; % A1    
    atmp = atmp + atmp(:,flpY,:); % A2 
    atmp = atmp + Q.^(kx+ky).*atmp; % A3    
    aout = atmp;
elseif SG == 7  
    aout = ain + Q.^(kz).*ain(:,flpY,:); % A2
elseif SG == 6  
    aout = ain + ain(:,flpY,:); % A2
elseif SG == 5  
    atmp = ain; % A1    
    atmp = atmp + atmp(flpX,:,flpZ);  % A2  
    aout = atmp + Q.^(kx+ky).*atmp;  % A3 
elseif SG == 4  
    aout = ain + Q.^(ky).*ain(flpX,:,flpZ);  % A2  
elseif SG == 3  
    aout = ain + ain(flpX,:,flpZ);  % A2  
elseif SG == 2  
    aout = ain + ain(flpX,flpY,flpZ); % A2
elseif SG == 1  
    aout = ain; % A1

%%% 2D cases %%%

elseif SG == -1
    aout = ain;
elseif SG == -2
    aout = ain + ain(flpX,flpY,:); % A2  
elseif SG == -3
    aout = ain + ain(flpX,:,:); % A2  
elseif SG == -4
    aout = ain + Q.^(ky).*ain(flpX,:,:); % A2  
elseif SG == -5
    atmp = ain;
    atmp = atmp + atmp(flpX,:,:); % A2  
    atmp = atmp + Q.^(kx+ky).*atmp; % A3
    aout = atmp;
elseif SG == -6 % cosines in 2d
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,:); % A3
    aout = atmp;
elseif SG == -7
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx).*atmp(flpX,:,:); % A3
    aout = atmp;
elseif SG == -8
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,:); % A3
    aout = atmp;
elseif SG == -9
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + atmp(flpX,:,:); % A3
    atmp = atmp + Q.^(kx+ky).*atmp; % A4
    aout = atmp;
elseif SG == -10 
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2,1,3]); % A3
    aout = atmp; 
elseif SG == -11
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2,1,3]); % A3
    atmp = atmp + atmp(flpX,:,:); % A4
    aout = atmp; 
elseif SG == -12
    atmp = ain; % A1 
    atmp = atmp + atmp(flpX,flpY,:); % A2
    atmp = atmp + permute(atmp(flpX,:,:),[2,1,3]); % A3
    atmp = atmp + Q.^(kx+ky).*atmp(flpX,:,:); % A4
    aout = atmp; 
elseif SG == -13
    atmp = ain; % A1 
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3=1
    aout = atmp;
elseif SG == -14
    atmp = ain; % A1 
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3=1
    atmp = atmp + permute(atmp(flpX,flpY,:),[2,1,3]); % A3
    aout = atmp;
elseif SG == -15
    atmp = ain; % A1 
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3=1
    atmp = atmp + permute(atmp,[2,1,3]); % A3
    aout = atmp;
elseif SG == -16
    atmp = ain; % A1 
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3=1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    aout = atmp;
elseif SG == -17
    atmp = ain; % A1 
    btmp = rotate(atmp);
    atmp = atmp + btmp + rotate(btmp); % A2, A2^3=1
    atmp = atmp + atmp(flpX,flpY,:); % A3
    atmp = atmp + permute(atmp(flpX,flpY,:),[2,1,3]); % A4
    aout = atmp; % 
    
%%% 1D cases %%%

elseif SG == 0 % 1D left-right symmetry (cosine series)
    aout = ain + ain(flpX,:,:); 
elseif SG == Inf % 1D no additional symmetry 
    aout = ain; 
else
    disp('This space group has not been implemented')
    aout=NaN(size(ain));
end

if nargout>1
    groupinfo = symmetrycharacteristics(SG);
    % averaging
    average = aout./groupinfo.order;
end

end

%----------------------------------------------------
function Aout = rotate(Ain)
% this rotates 120 degrees in Fourier space
% (entries rotated in from outside the box [-M,M] are set to zero)
% corresponding to 
%    -1 -1   i.e. the transpose inverse of   0  -1
%     1  0                                   1  -1

M = (size(Ain)-1)/2;
M(length(M)+1:3) = 0;
Aout=altzeros(2*M+1,Ain(1));
[kx,ky]=ndgrid(-M(1):M(1),-M(2):M(2),-M(3):M(3));

% We use the decomposition
%   [ -1 -1 ]  =  [ -1 0 ]  [ 1 1 ]  [ 0 1 ] 
%   [  1  0 ]     [  0 1 ]  [ 0 1 ]  [ 1 0 ] 
% first shear in x, then flip x, then exchange x and y

% shear in x-direction with matrix 
%   1 1 
%   0 1
indAout=(kx<=M(1)+ky & kx>=-M(1)+ky);
indAin=(kx<=M(1)-ky & kx>=-M(1)-ky);
Aout(indAout)=Ain(indAin);

% flip the x coordinate
Aout=Aout(2*M(1)+1:-1:1,:,:);

% exchange x and y
Aout=permute(Aout,[2 1 3]);
        
end
%----------------------------------------------------


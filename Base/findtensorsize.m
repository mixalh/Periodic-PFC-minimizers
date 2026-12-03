function N = findtensorsize(K,tau,SG)
% determines the size of the tensor needed to acoomodate
% all Fourier modes with |k|_tau <= K

groupinfo=symmetrycharacteristics(SG);
J=groupinfo.J;
KK(1:groupinfo.dim) = K;
KK(groupinfo.dim+1:3) = 0;

if J == 1
   ell=sqrt([tau;tau;tau]); 
elseif J == 2
   if groupinfo.dim==3
       ell=sqrt([tau(1);tau(1);tau(2)]);
   else
       ell=sqrt([tau(1);tau(2);tau(2)]);
   end
else
   ell=sqrt(tau); 
end   

if strcmp(groupinfo.type,'hex') || strcmp(groupinfo.type,'tri')
    % the ellipse/ellipsoid of Fourier modes is skewed in (x,y)
    % leading to a slightly more complicated formula
    N(1:2)=ceil(altsup(2*KK(1:2)./sqrt(3*ell(1:2)'.^2)));
    N(3)=ceil(altsup(KK(3)/ell(3)));
else
    % simple if groups is not trigonal or hexagonal 
    N=ceil(altsup(KK./ell(:)')); % Maybe this is reasonable?
end

end


 

function u4 = BuildRealSol(u)

cs=size(u);
K=(cs(1)-1)/2;

M = max(K+1,32);
u3=zeros(2*M,2*M,2*M);
pos=M+1+(-K:K);
u3(pos,pos,pos)=u;
u4=(2*M)^3*ifftn(ifftshift(u3));
u4=real(u4);
% u4(end+1,:,:)=u4(1,:,:);
% u4(:,end+1,:)=u4(:,1,:);
% u4(:,:,end+1)=u4(:,:,1);
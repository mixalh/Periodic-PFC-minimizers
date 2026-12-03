function [rmin,testfun]=polynomialsnegative(Y,Z,W)
% Tries to find the (approximately) minimal r=rmin 
% for which the radii polynomials are negative
% Also returns the polynomials used (which need to be negative) 
% If Y,Z,W are intervals the result is guaranteed via interval arithmetic
%
% Y is a column vector bounding the components ||T_i(x)-x_i|| <= Y(i)
% Z is a matrix bounding the derative components ||D_jT_i(x)|| <= Z(i,j)
% W is a tensor bounding ||D_jT_i(x+y) - D_jT_i(x)|| <=  sum_k W(i,j,k) ||y_k||
% One may take W(i,j,k) bounding sup_|z|<=r_* ||D_jD_kT_i(x+z)|| but not necessarily

L=length(Y);

% floating point versions
Yf=altsup(Y);
Yf=max(Yf,realmin);
Zf=altsup(Z);
Wf=altsup(W);
WWf= @(r) reshape(reshape(Wf,[],L)*r,L,L);
WW2f= @(r) reshape(reshape(permute(Wf,[1 3 2]),[],L)*r,L,L);
Pf = @(r) Yf + Zf*r+ WWf(r)*r/2 - r;
DPf = @(r) Zf+(WWf(r)+WW2f(r))/2 - eye(L);

% interval arithmetic versions
WW= @(r) reshape(reshape(W,[],L)*r,L,L);
Pintval = @(r) Y + Z*r+ WW(r)*r/2 -r;
M = @(r) Z + WW(r);

% find approximate zero
r0=zeros(L,1);
newtoncounter=0;
dr0=1;
while newtoncounter<=10 && norm(dr0)>1e-15
    dr0=-DPf(r0)\Pf(r0);
    r0=r0+dr0;
    newtoncounter=newtoncounter+1;
end
r0=max(r0,realmin);

% determine search direction such that the components in Pf 
% decrease "equally" relative to the scale r0
direction=-DPf(r0)\r0;
% normalize the direction
direction=direction./r0;
direction=direction/max(direction);

success=false;
partialsuccess=false;
rmin=NaN;
if all(r0>=0)
    r2=r0; 
    n=-52;
    % search for negative point
    while n<=150 && ~partialsuccess && all(r2>0)
        if all(Pintval(r2)<0) 
            rmin=r2;
            partialsuccess=true;
        else
            % step is search direction
            r2=r0.*(ones(L,1)+direction*2^n);
            n=n+1;
        end
    end
end
if partialsuccess
    % check contractivity
    if L==1
        Q=@(r) M(r)-1;
    elseif L==2
        % direct characterization for dimension 2
        Q=@(r) [trace(M(r))-2 ; trace(M(r))-deter(M(r))-1];
    else
        Q=@(r) CollatzWielandt(M(r))-1;           
    end
    if all(Q(rmin)<0)
        success=true;
    end
end
         
if ~success 
    disp('Radii polynomials not negative simultaneously');
    rmin=NaN;
    testfun=@(r) NaN;
else
    % return the functions to check
    testfun=@(r) [Pintval(r);Q(r)];
end

end

function PFupperbound=CollatzWielandt(A)
% provides upper bound on the spectral radius of A
% where A is assumed to have nonnegative elements.
% upper bound is rigorous in case A is interval matrix

[eigenvectors,eigenvalues]=eig(mid(A));
[~,m]=max(diag(eigenvalues));
y=abs(eigenvectors(:,m));
y=max(y,eps); % no division by 0
if exist('intval','file') && isintval(A(1))
    y=intval(y);
end
PFupperbound=max((A*y)./y);
if exist('intval','file') && isintval(A(1))
    PFupperbound=intval(sup(PFupperbound));
end
end


function detM=deter(M)
% determinant of a 2x2 matrix
    detM=M(1,1)*M(2,2)-M(1,2)*M(2,1);
end
function [x,y,z,u] = plotsolution(c,kappa,SG,level,multiple,resolution,viewangle,skewed,phase)
% given the Fourier coefficients c and domain size parameters kappa
% transforms to the solution u in real space and plots an isosurface at u = level.
% Optionally, plot multiple cells, increase the resolutions and set the viewing angle,
% or plot, when skewed=true a trigonal/hexagonal cell (only nice with high resolution)

% some defaults
if ~exist('multiple','var') || isempty(multiple)
    multiple=[1 1 1];
end
if ~exist('resolution','var') || isempty(resolution)
    resolution=[0 0 0];
end
if ~exist('viewangle','var') || isempty(viewangle)
    viewangle=3;
end
if ~exist('skewed','var')
    skewed=false;
end
if ~exist('phase','var')
    phase=[0 0 0];
end
if exist('intval','file')
    setround(0); % make sure we round to nearest
end

if exist('intval','file') && isintval(c(1))
    c=mid(c);
    kappa=mid(kappa);
end

groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
D = groupinfo.dim;
% convert the parameters kappa to scale of the rectangles
if D==3
    if J==1
        scale=2*pi./sqrt([kappa;kappa;kappa]);
    elseif J==2
        scale=2*pi./sqrt([kappa(1);kappa(1);kappa(2)]);
    else % J==3
        scale=2*pi./sqrt(kappa);
    end
elseif D==2
    if J==1
        scale=2*pi./sqrt([kappa;kappa]);
    else %J==2
        scale=2*pi./sqrt(kappa);
    end
    scale(3)=1; % trivial direction
else % D==1
    scale=[2*pi./sqrt(kappa),1,1]; % 2 trivial direction
end
if strcmp(groupinfo.type,'tri') || strcmp(groupinfo.type,'hex')
    % for trigonal and hexagonal groups convert to rectangular coordinates
    c=hextorect(c);
    % and rescale appropriately
    scale(1)=scale(1)*2;
    scale(2)=scale(2)*2/sqrt(3);
    if skewed
        % double accuracy in y-direction
        multiple(2)=multiple(2)*2;
        resolution(2)=resolution(2)*2;
    end
else
    skewed=false; % no tri/hex cell if the symmetry doesn't match
end

M = (size(c)-1)/2;
M(length(M)+1:3)=0;
resolution(length(resolution)+1:3)=1;

% deal with improving resolution
N=max(M,resolution);
cN=altzeros(2*N+1);
cN(N(1)+1+(-M(1):M(1)),N(2)+1+(-M(2):M(2)),N(3)+1+(-M(3):M(3)))=c;
[px, py,pz] = meshgrid(phase(2)*(-N(2):N(2)), phase(1)*(-N(1):N(1)), ... 
    phase(3)*(-N(3):N(3)));
cN = cN.*exp(1i*pi*(px+py+pz));

% transform to physical space
u=prod(2*N+1)*ifftn(ifftshift(cN));
u=real(u);
% multiple cells
% u=repmat(u,multiple);
% multiple cells
if min(multiple) < 1 && max(multiple) > 1
    disp('Make up your mind! Either bigger or smaller ...');
    return;
elseif min(multiple) < 1
    N1 = ceil(multiple.*size(u));
    u = u(1:N1(1),1:N1(2),1:N1(3));
    scale = scale.*multiple';
    multiple = [1 1 1];
    N = (size(u)-1)/2;
else
    u=repmat(u,multiple);
end
% make nicely periodic
u(end+1,:,:)=u(1,:,:);
u(:,end+1,:)=u(:,1,:);
u(:,:,end+1)=u(:,:,1);

% set the scale of the axes
Lx=scale(1)*linspace(0,multiple(1),(2*N(1)+1)*multiple(1)+1);
if skewed
    Ly=scale(2)*linspace(-multiple(2)/2,multiple(2)/2,(2*N(2)+1)*multiple(2)+1);
else
    Ly=scale(2)*linspace(0,multiple(2),(2*N(2)+1)*multiple(2)+1);
end
Lz=scale(3)*linspace(0,multiple(3),(2*N(3)+1)*multiple(3)+1);

% permutation because (plot)isosurf expects meshgrid rather than ndgrid
u=permute(u,[2 1 3]);
[x,y,z]=meshgrid(Lx,Ly,Lz);
if skewed
    % cut some pieces off to obtain the skewed cell
    % with corners (-1/2,sqrt(3)/2,0) and (0,1,0) and (0,0,1)
    %u(y>max(Ly)-x/sqrt(3))=-1e100;
    %u(y<-x/sqrt(3))=-1e100;
    %u(x>max(Lx)/2)=-1e100;
end
PlotIsosurf(x,y,z,u,level,viewangle);

xlabel('x')
ylabel('y')
zlabel('z')
axis([min(Lx),max(Lx),min(Ly),max(Ly),min(Lz),max(Lz)])

function t = AllReal(SG)

% Check for + -> - symmetry as that means coeffs are real.
% This checks that the fundamental domain has that symmetry.
K = 10;
% [kx,ky,kz] = meshgrid((-K:K));
% ksym = symmetryfundamentaldomain(kx,ky,kz,SG);
% ksym2 = symmetryfundamentaldomain(kx(ksym),ky(ksym),kz(ksym),SG);
% ksym3 = symmetryfundamentaldomain(kx(ksym),ky(ksym),kz(ksym),2);
% s = min(1,sum(ksym3(:) ~= ksym2(:)));

% This is an alternative test: do coeffs in this group have the symmetry.
% There are a few groups where below is different from above, like 216.
% I am going to assume we are OK if either is true.
%
% Not all groups are subgroups of 2, so above shouldn't always work!

groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
D = groupinfo.dim;

kappa = ones(J,1);
parameters.sizing.K = K;
N = findtensorsize(parameters.sizing.K,kappa,SG);
parameters.sizing.N = N;
% Set up the parameter format.
parameters.problem = PFCproblemparameters;
parameters.problem.fixeddomain = false;
parameters.problem.kappa = kappa;
parameters.problem.mean = 0;
parameters.problem.alpha = 0;
parameters.sizing.tau = kappa;
parameters.problem.SG = SG;

Nini = parameters.sizing.N;
ini = altzeros([2*Nini(1)+1,2*Nini(2)+1,2*Nini(3)+1]);
ini = ini + randn(size(ini)) + 1i*randn(size(ini));
c = settensorsize(ini,N);
b = fulltoreduced(c,parameters.sizing,parameters.problem);
c = reducedtofull(b,parameters.sizing,parameters.problem);

if D == 3
    [Nx, Ny, Nz] = size(c);
    Nx = (Nx-1)/2;
    Ny = (Ny-1)/2;
    Nz = (Nz-1)/2;
    [kx,ky,kz] = meshgrid((-Nx:Nx),(-Ny:Ny),(-Nz:Nz));
    c = c.*(kx+ky+kz);
elseif D == 2
    [Nx, Ny] = size(c);
    Nx = (Nx-1)/2;
    Ny = (Ny-1)/2;
    [kx,ky] = meshgrid((-Nx:Nx),(-Ny:Ny));
    c = c.*(kx+ky);
else
    Nx = length(c);
    Nx = (Nx-1)/2;
    kx = meshgrid((-Nx:Nx));
    c = c.*kx;
end

t = sum(abs(sum(c(:))) > 1e-8);

%s = min(s,t);
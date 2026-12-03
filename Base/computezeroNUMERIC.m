function [xout, parameters, flag] = computezeroNUMERIC(xin,parameters)
% performs Newton iterations to find a zero of the problem F=0 starting at xin
% Here xin.b contains the symmetry reduced variables
% and xin.kappa contains the domain parameters (variables only if the domain is not fixed)
%
% If the domain size is variable, we iterate the Newton algorithm
% after updating tau by kappa several times using a linesearch, to stabilize to tau=kappa.
% Note that tau, which is initially parameters.sizing.tau,
% is used to determine which indices are computed on, namely |k|_tau <= K.
%
% The outputs are the solution structure x AND the parameters and a flag
%
% It is not ideal to return parameters however, changes in kappa can lead
% to size changes. This way we manage the size corrections where they
% happen.
%
% Flag: 0 - A-OK, 1 no convergence, 2 kappa too small. 4 - rcond < 1e-18
% the sum of flags is returned. most common: 0, 3, 5, 1, 7

SG=parameters.problem.SG;
groupinfo=symmetrycharacteristics(SG);
J=groupinfo.J;
M=length(xin.b);
flag = 0;
QUIET = 0;
RC = 1;

initproblem = parameters.problem;

% define indices
ixb=1:M;
ixkappa=M+1:M+J;

x=xin;
nsteps=24;
% maximum number of steps in Newton iteration on |k|_tau<=K
% for each fixed tau
if ~parameters.problem.fixeddomain
    msteps=8;
    % maximum number of updates of tau
    % (since kappa changes during the iterations)
    % hence this may influence which modes satisfy |k|_kappa <= K
    % and we would like to stabilize this so that in the end tau=kappa
else
    msteps=0;
end
normdkappa=1;
m=1;
if QUIET ~=0
    disp('Start of Newton iterations')
end
while m<=msteps && normdkappa>1e-13 && min(x.kappa) > .01 && RC > 1e-15
    normdx=1;
    n=1;
%    kappa_old = x.kappa;
    while n<=nsteps && normdx>1e-13 && min(x.kappa) > .01 && RC > 1e-15
        % Newton iterations for fixed tau
        F=determineF(x,parameters);
        [~,DF]=determineDF(x,parameters);
        RC = rcond(DF);
        if RC > 1e-15
            dx=-DF\F;
            % kappa is real (an imaginary part only comes from rounding when b is complex)
            dx(ixkappa)=real(dx(ixkappa));
            normdx=norm(dx);
            if QUIET ~=0
                disp(n)
                disp(['stepsize is ',num2str(normdx)])
            end
            x.b=x.b+dx(ixb);
            x.kappa=x.kappa+dx(ixkappa);
            if min(x.kappa) < 0
                x.kappa = abs(x.kappa - 2*dx(ixkappa));
            end
        end
        n=n+1;
    end
    c=reducedtofull(x.b,parameters.sizing,parameters.problem);
    % disp(['stepsize in tau is ',num2str(normdtau)]);
    % update tau
    parameters.sizing.tau=x.kappa;    
    % update variables with this new tau
    N=findtensorsize(parameters.sizing.K,parameters.sizing.tau,SG);
    parameters.sizing.N=N;
    c=settensorsize(c,N);
    x.b=fulltoreduced(c,parameters.sizing,parameters.problem);
    M=length(x.b);
    ixb=1:M;
    ixkappa=M+1:M+J;
    m=m+1;
end

if ~parameters.problem.fixeddomain
    % fix domain for final iterations
    parameters.problem.fixeddomain=true;
end

normdxb=1;
n=1;
if QUIET ~=0
    if msteps~=0
        disp(['after ',int2str(m-1),' steps in tau, final iterations for fixed domain']);
    end
end
while n<=nsteps && normdxb>1e-15 && min(x.kappa) > .01 && RC > 1e-15
    % the domain has now been fixed, so that tau=kappa
    F=determineF(x,parameters);
    [~,DF]=determineDF(x,parameters);
    RC = rcond(DF);
    if RC > 1e-15
        dxb=-(DF)\F;
        normdxb=norm(dxb);
        if QUIET ~=0
            disp(['stepsize is ',num2str(normdxb)])
        end
        x.b=x.b+dxb;
    end
    n=n+1;
end
xout.b=x.b;
xout.kappa=x.kappa;
if QUIET ~=0
    disp('End of Newton iterations')
end

if normdxb > 1e-12
    flag = 1;
end

if min(x.kappa) < 0.01
    flag = 2+flag;
end

if RC < 1e-15
    flag = flag + 4;
end
% make sure we don't change any relevant flags.
parameters.problem = initproblem;

end

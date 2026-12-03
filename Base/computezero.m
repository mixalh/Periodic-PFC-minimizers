function [xout, parameters, flag] = computezero(xin,parameters)
% performs Newton iterations to find a zero of the problem F=0 starting at xin
% Here xin.b contains the symmetry reduced variables
% and xin.kappa contains the domain parameters (variables only if the domain is not fixed)
%
% If the domain size is variable, we iterate the Newton algorithm
% after updating tau by kappa several times, to stabilize to tau=kappa.
% Note that tau, which is initially parameters.sizing.tau,
% is used to determine which indices are computed on, namely |k|_tau <= K.
%
% Outputs: xout, parameters with parameters.sizing the sizing (K,tau,N) of xout.b
% (parameters.problem is returned unchanged), and flag: 0 ok, or the sum of
% 1 no convergence, 2 kappa too small, 4 rcond < 1e-15, 8 empty reduced set after resizing

initproblem=parameters.problem;
if ~isfield(parameters.problem,'mixedterm')
    parameters.problem.mixedterm=false;
end
SG=parameters.problem.SG;
groupinfo=symmetrycharacteristics(SG);
J=groupinfo.J;
M=length(xin.b);
flag=0;
QUIET=0;
RC=1;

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
modeschanged=true;
m=1;
if QUIET~=0
    disp('Start of Newton iterations')
end
while m<=msteps && modeschanged && min(x.kappa) > .025 && RC > 1e-15
    normdx=1;
    n=1;
    while n<=nsteps && normdx>1e-13 && min(x.kappa) > .025 && RC > 1e-15
        % Newton iterations for fixed tau
        F=determineF(x,parameters);
        [~,DF]=determineDF(x,parameters);
        RC=rcond(DF);
        if RC > 1e-15
            dx=-DF\F;
            % kappa is real (an imaginary part only comes from rounding when b is complex)
            dx(ixkappa)=real(dx(ixkappa));
            normdx=norm(dx);
            if QUIET~=0
                disp(n)
                disp(['stepsize is ',num2str(normdx)]);
            end
            x.b=x.b+dx(ixb);
            x.kappa=x.kappa+dx(ixkappa);  
            if min(x.kappa) < 0
                x.kappa=abs(x.kappa-2*dx(ixkappa));
            end
        end
        n=n+1;
    end
    c=reducedtofull(x.b,parameters.sizing,parameters.problem);
    normdtau=norm(parameters.sizing.tau-x.kappa);
    if QUIET~=0
        disp(['stepsize in tau is ',num2str(normdtau)]);
    end
    tau_save=parameters.sizing.tau;
    N_save=parameters.sizing.N;
    % update tau
    parameters.sizing.tau=x.kappa;    
    % update variables with this new tau
    N=findtensorsize(parameters.sizing.K,parameters.sizing.tau,SG);
    parameters.sizing.N=N;
    c=settensorsize(c,N);
    b=fulltoreduced(c,parameters.sizing,parameters.problem);
    if isempty(b)
        warning('SG %d: no modes left in the reduced set for N = [%s], returning with flag 8', ...
            SG, num2str(N));
        parameters.sizing.tau=tau_save;
        parameters.sizing.N=N_save;
        flag=flag+8;
        xout.b=x.b;
        xout.kappa=x.kappa;
        parameters.problem=initproblem;
        return
    end
    % stop updating tau when the reduced mode set does not change
    modeschanged=~isequal(N,N_save) || length(b)~=M;
    x.b=b;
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
if QUIET~=0 && msteps~=0
    disp(['after ',int2str(m-1),' steps in tau, final iterations for fixed domain']);
end
while n<=nsteps && normdxb>1e-15 && (initproblem.fixeddomain || min(x.kappa) > .01) && RC > 1e-15
    % the domain has now been fixed, so that tau=kappa
    F=determineF(x,parameters);
    [~,DF]=determineDF(x,parameters);
    RC=rcond(DF);
    if RC > 1e-15
        dxb=-DF\F;
        normdxb=norm(dxb);
        if QUIET~=0
            disp(['stepsize is ',num2str(normdxb)])
        end
        x.b=x.b+dxb;
    end
    n=n+1;
end
xout.b=x.b;
xout.kappa=x.kappa;
if QUIET~=0
    disp('End of Newton iterations')
end

if normdxb > 1e-12
    flag=flag+1;
end
if ~initproblem.fixeddomain && min(x.kappa) < 0.01
    flag=flag+2;
end
if RC < 1e-15
    flag=flag+4;
end
parameters.problem=initproblem;

end


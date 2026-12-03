function [OutSols, haltflag] = ContMPA(Sol, mbound, turns, MaxDM, MismatchTol, MinDsScale, BranchSwitchRetryMax)
%ContMPA  ... (see FollowBranch's own header note on the last three
%   optional args, added for SG136's genuine double-fold around
%   alpha~0.67-0.705 -- confirmed directly from PlotData's raw per-step
%   trace: m walks down, up past its start, then down again, i.e. two
%   real turning points, not a numerical fluke. The "Branch switching?"
%   guard below was killing that continuation outright the first time it
%   got stuck at the floor step size, before ever giving the turn-count
%   budget (TURNS) a chance to matter.
%     MismatchTol          multiplies ds for the corrector/predictor
%                           mismatch threshold (default 4, unchanged)
%     MinDsScale            scales dsmin, i.e. how fine a step the walk
%                           may fall back to before being declared stuck
%                           (default 1, unchanged; <1 allows finer steps)
%     BranchSwitchRetryMax  extra retries AT the floor step size, each one
%                           shrinking the floor by another factor of 10,
%                           before giving up with haltflag=1 (default 0,
%                           unchanged: today's immediate-failure behavior)
%
%   HALTFLAG codes (per direction, [forward backward]):
%     0  left mbound normally          1  branch switch (stuck at floor ds)
%     2  nu ~ 0 (degenerate)           3  rcond(DG) < 1e-20
%     4  kappa collapse (min kappa < 1e-3, or through zero)
%     5  NaN in state                  6  repeated Newton failure
%     7  turning-point cap (TURNS)     8  energy out of sane range
%     9/12/13  large basis with tiny kappa / basis > 4000
%     10 Newton "converged" with res >= 1e-12
%     14 resolution cap: CheckResize would grow the basis to >= MaxModes
%        (3000). Typically hit after the branch has folded past the
%        uniform crossing and drifted onto a large-cell (kappa -> 0) sheet.
%     15 closed loop detected          16 no symmetric modes after resize
%     17 step budget (kmax) exhausted

warning off;
if ~exist('mbound','var') || isempty(mbound)
    mbound = [0 1];
end
if ~exist('turns','var') || isempty(turns)
    turns = [0 0];
end

if ~exist('MaxDM','var') || isempty(MaxDM)
    MaxDM = (max(mbound)-min(mbound))/100;
end
if ~exist('MismatchTol','var') || isempty(MismatchTol)
    MismatchTol = 4;
end
if ~exist('MinDsScale','var') || isempty(MinDsScale)
    MinDsScale = 1;
end
if ~exist('BranchSwitchRetryMax','var') || isempty(BranchSwitchRetryMax)
    BranchSwitchRetryMax = 0;
end

if length(turns) == 1
    turns = [turns turns];
end

if length(mbound) > 2
    mbound = [min(mbound) max(mbound)];
end

haltflag2 = [];
% Increase in m;
kmax = 1800;

[Sols1, Mvec1, Evec1, nuvec1, haltflag1] = Wrapper(Sol,1,kmax,mbound,turns(1),MaxDM,MismatchTol,MinDsScale,BranchSwitchRetryMax);
cM =  Mvec1-mean(Mvec1);
ddM = find(cM(1:end-1).*cM(2:end) < 0);
cE =  Evec1-mean(Evec1);
ddE = find(cE(1:end-1).*cE(2:end) < 0);
%if (length(ddM) <  3) && (length(ddE) <  3) && (Mvec1(1) >= mbound(1)) && turns(2) > -1 && ~(haltflag1 == 15)
% decrease in m unless we think we already have a loop or we started at
    % left
%if ~(haltflag1 == 15) && (Mvec1(1) >= mbound(1))
    [Sols2, Mvec2, Evec2, nuvec2, haltflag2] = Wrapper(Sol,-1,kmax,mbound,turns(2),MaxDM,MismatchTol,MinDsScale,BranchSwitchRetryMax);

    AllSols = [fliplr(Sols2(2:end)) Sols1];
    Allm = [fliplr(Mvec2(2:end)) Mvec1];
    AllE = [fliplr(Evec2(2:end)) Evec1];
    Allnu = [fliplr(nuvec2(2:end)) nuvec1];
%else
%     AllSols = Sols1;
%     Allm = Mvec1;
%     AllE = Evec1;
%     Allnu = nuvec1;
%     disp('Just continuing in one direction');
% end

if min(Allm) < mbound(1)
    [~, ind] = min(abs(Allm-mbound(1)));
    x = AllSols(ind).x;
    par = AllSols(ind).parameters;
    par.problem.mean = mbound(1);
    [x, par] = computezeroNUMERIC(x,par);
    AllSols(ind).x = x;
    AllSols(ind).parameters = par;
    AllSols(ind).m = mbound(1);
    Allm(ind) = mbound(1);
    AllE(ind) = determineE(x,par);
    AllSols(ind).E = AllE(ind);
end

ind = find(AllE < .1);
OutSols.AllSols = AllSols(ind);
OutSols.Allm = Allm(ind);
OutSols.AllE = AllE(ind);
OutSols.Allnu = Allnu(ind);

haltflag = [haltflag1 haltflag2];
warning on;

end
%------------------------------------------------------------
function [Sols, Mvec, Evec, nuvec, haltflag] = Wrapper(Sol,DIR,KMAX,MBOUND,TURNS, MAXDM, MismatchTol, MinDsScale, BranchSwitchRetryMax)

x.b = Sol.x.b;
x.kappa = Sol.x.kappa;
parameters = Sol.parameters;

m = parameters.problem.mean;
dm = 1e-6;
m0 = m;
mp = m0 + dm;
% mp (and dm below) are also used further down as a small probe step for
% estimating the initial arclength step size ds0 -- unrelated to dFdm,
% kept as-is.

% dFdm: previously a central finite difference (2 full nonlinear
% determineF evaluations); now analytic -- see AnalyticDFDm.m.
dFdm = AnalyticDFDm(x, parameters);
% determineDF_Cached: see NSolve_Cont_M.m/CachedCounters.m -- also primes
% the shared counters() cache before FollowBranch's Newton loop starts.
[~, DF] = determineDF_Cached(x,parameters);
bb = DF\dFdm;
dmds = 1/sqrt(1+norm(bb)^2);
dbds = bb*dmds;

YDot = DIR*[dbds; dmds];
YOld = [x.b;x.kappa;m];
YPred = YOld + dm*YDot;
parameters.problem.mean = mp;
parameters.problem.fixeddomain = 1;
parameters.problem.kappa = x.kappa;
xN = computezeroNUMERIC(x,parameters);
parameters.problem.fixeddomain = 0;
xN.kappa = x.kappa;

dY = sqrt(norm(xN.b-x.b)^2 + norm(xN.kappa-x.kappa)^2 + dm^2);
ds0 = max(1e-4,dm/dY*abs(max(MBOUND)-max(0,min(MBOUND)))/250);

[Mvec, Evec, nuvec, Sols, haltflag] = FollowBranch(Sol, YPred, YDot, KMAX,MBOUND, ds0,TURNS, MAXDM, MismatchTol, MinDsScale, BranchSwitchRetryMax);
% disp(['Branch with direction ',num2str(DIR),' completed. Halted with code: ', num2str(haltflag)]);

end
%------------------------------------------------------------
function [Mvec, Evec, nuvec, Sols, haltflag] = FollowBranch(Sol, YPred, YDot,KMAX,MBOUND, ds,TURNS, MAXDM, MismatchTol, MinDsScale, BranchSwitchRetryMax)

parameters = Sol.parameters;
Lb = length(Sol.x.b);
Lk = length(Sol.x.kappa);
m = parameters.problem.mean;
ms = max(MBOUND) - min(MBOUND);
alpha = parameters.problem.alpha;
SG = parameters.problem.SG;
dm = min([MAXDM,ms/100]);

dsmax = min(1000*ds,1e-1);
dsmin = ds/100 * MinDsScale;
kmax = KMAX;
Nopt = 6;

haltflag = 0;
Mvec = [m];
[E, nu] = determineE(Sol.x,Sol.parameters);
Evec = [E];
nuvec = [nu];
Sols = [];
TSol.x.b = Sol.x.b;
TSol.x.kappa = Sol.x.kappa;
TSol.E = E;
TSol.m = m;
TSol.parameters = Sol.parameters;
Sols = [Sols TSol];
k = 0;

% LastSize = 0;
retry = 0;
branch_switch_retry = 0;
YOld = YPred;
YDotOld = YDot;
Y = YOld;

while m >= MBOUND(1) && m <= MBOUND(2) && haltflag == 0 && k < kmax

    % Guards the E_step/Lb_preresize reuse below: reset every iteration so
    % a stale E_step from an earlier iteration (e.g. one where OutFlag
    % carried over unchanged through the branch-switching path, which
    % zeroes Y without touching OutFlag or recomputing E_step) can never
    % be mistaken for a fresh match. Only the res<1e-12 && tt>1e-13 branch
    % below, which computes E_step on the CURRENT x, sets this true.
    E_step_valid = false;

    [Y, YDot, flag, res, nits, DG] = NSolve_Cont_M(YPred,YDot, parameters);

    if flag ~=0 && res < 1e-12
        flag = 0;
        ds = max(dsmin,ds/2);
    end
    if flag ==0 && res >= 1e-12
        haltflag = 10;
    end

    %if flag == 0 && haltflag == 0
    if norm(Y-YPred) > MismatchTol*ds % Not sure about this. If too small, too many
        % false positives after a bad first guess on new branch.
        % If too large, nothing caught ... sigh. Should be ~2
        if ds < 1.01*dsmin
            if branch_switch_retry < BranchSwitchRetryMax
                % Confirmed on SG136 around alpha~0.67-0.705: a genuine
                % double-fold in m (PlotData's raw per-step trace shows m
                % walking down, back up past its start, then down again),
                % not a branch switch -- the old code declared haltflag=1
                % the FIRST time it got stuck at the floor, never giving
                % the fold a chance. Push the floor down further and keep
                % trying before concluding it's a real switch.
                branch_switch_retry = branch_switch_retry + 1;
                dsmin = dsmin / 10;
                ds = dsmin;
                YPred = YOld + ds*YDotOld;
                k = k+1;
            else
                fprintf('\n');
                disp(['Branch switching? SG = ', num2str(SG)]);
                fprintf('\n');
                Y(1:Lb) = 0*Y(1:Lb);
                res = 1;
                nu = 0;
                k = kmax + 10;
                haltflag = 1;
                %            fprintf(repmat(' ', 1, LastSize));
            end
        else
            ds = max(ds/10, dsmin);
            YPred = YOld + ds*YDotOld;
            k = k+1;
        end
    else
        m = Y(end);
        parameters.problem.mean = m;
        tt = rcond(DG);
        dsold = ds;
        if res < 1e-12 && tt > 1e-13
            fac = max(.5,min(2,sqrt(Nopt/nits)));
            mstep = max(abs(YOld(end)-Y(end)),abs(ds*(YDot(end))));
            if mstep > dm
                ds = ds*min(3/4,max(1/8,dm/mstep));
            else
                ds = max(dsmin,min(dsmax,fac*ds));
            end
            if (max(norm(YOld((end-Lk):(end-1))-Y((end-Lk):(end-1))),abs(ds*(YDot((end-Lk):(end-1)))))*norm(Y(Lb + (1:Lk))) > 1e-2) 
                ds = max(dsmin, ds/2);
            elseif min(Y((end-Lk):(end-1))./YOld((end-Lk):(end-1))) < .75
                ds = max(dsmin, ds/2);
            end
            x.b = Y(1:Lb);
            x.kappa = Y(Lb + (1:Lk));
            Lb_preresize = Lb;   % see reuse of E_step/nu after CheckResize below
            [E_step, nu] = determineE(x,parameters);
            E_step_valid = true;
            if sqrt(nu) < alpha/100
                ds = max(dsmin,.75*ds);
            end
            if nu > 0
                YOld = Y;
                YDotOld = YDot;
                YPred = Y + ds*YDot;
                k = k+1;
                OutFlag = 1;
            else
                OutFlag = 0;
            end
            ds = .75*ds + .25*dsold;
        else
            ds = max(ds/10,dsmin);
            YPred = YOld + ds*YDotOld;
            YDot = YDotOld;
            Y = YOld;
            Lb = length(Y) - Lk - 1;
            OutFlag = 0;
            k = k+1; % Count failed steps.
            if retry > 3
                YDot = 0*YDot;
                YPred = 0*YPred;
                Y(1:Lb) = 0*Y(1:Lb);
                res = 1;
                nu = 0;
                haltflag = 6;
            end
            retry = retry + 1; % Three tries with smaller ds.
        end

        % kappa collapse guard: was min((Lb + (1:Lk))) -- the INDICES, not
        % the kappa values, so it was always >= Lb+1 and never fired (code
        % 4 was dead). Physical kappa in AlphaStart.mat is >= ~0.05; 1e-3
        % (or kappa going negative through zero) means the cell size has
        % run away, not a real solution.
        kappa_min = min(real(Y(Lb + (1:Lk))));
        if nu < min(1e-8*alpha^2,1e-10) || tt < 1e-20 || max(isnan(Y)) > 0 || kappa_min < 1e-3
            Y(1:Lb) = 0*Y(1:Lb);
            if max(isnan(Y(Lb + (1:Lk)))) > 0
                Y(Lb + (1:Lk)) = 1 + 0*Y(Lb + (1:Lk));
            end
            if ~isempty(Mvec)
                Y(end) = min(Mvec)/2;
            else
                Y(end) = 0;
            end
            YDot = Y;
            YDot(end) = - 1;
            ds = dsmax;
            YPred = Y;
            OutFlag = 0;
            k = kmax+10;
            if nu < min(1e-8*alpha^2,1e-10)
                haltflag = 2;
            elseif tt < 1e-20
                haltflag = 3;
            elseif kappa_min < 1e-3
                haltflag = 4;   % kappa collapse
            else
                haltflag = 5;   % NaN in Y
            end
        end


        if length(Mvec) > 100
            dM = Mvec-mean(Mvec);
            ddM = sum(dM(1:end-1).*dM(2:end) < 0);
            dE = Evec-mean(Evec);
            ddE = sum(dE(1:end-1).*dE(2:end) < 0);
            if ddM > 4 && ddE > 4% dd should be 2 for any close loop.
                % we should get TWO loops this way: DIR = +/-1.
                OutFlag = 0;
                haltflag = 15;
            end
            dM = diff(Mvec);
            if sum(dM(1:end-1).*dM(2:end) < 0) > TURNS && m < .7*MBOUND(2)
                OutFlag = 0;
                haltflag = 7;
            end
        end
        if m < MBOUND(1) || m > MBOUND(2)
            OutFlag = 1;
        end

        if OutFlag == 1 % we took a succesful step! save data and check sizing
              [Y, YDot, YPred, Lb, parameters, FLAG] = CheckResize(Y,YDot,YPred,parameters, Lb);
            if length(x.b) > 3000 && min(x.kappa) < 5e-4
                haltflag = 9;
            elseif length(x.b) > 1500 && min(x.kappa) < 2e-4
                haltflag = 12;
            elseif length(x.b) > 4000
                haltflag = 13;
            elseif FLAG == 1
                haltflag = 14;   % resolution cap (basis would reach MaxModes)
            elseif FLAG == 2
                haltflag = 16;   % no symmetric modes after resize
            else
                YOld = Y;
                YDotOld = YDot;
                x.b = Y(1:Lb);
                x.kappa = Y(Lb + (1:Lk));
                if E_step_valid && Lb == Lb_preresize
                    % CheckResize left Y/x untouched (the common case --
                    % resizing is occasional), so x here is bit-for-bit the
                    % same point already evaluated a few lines up as
                    % E_step/nu. determineE is a full nonlinear energy
                    % evaluation (convolution + reducedtofull); reuse
                    % instead of recomputing it on an unchanged point.
                    E = E_step;
                else
                    [E, nu] = determineE(x,parameters);
                end
                Evec = [Evec E];
                if E < -2*alpha || E > sqrt(alpha)
                    haltflag = 8;
                end
                nuvec = [nuvec nu];
                TSol.x.b = x.b;
                TSol.x.kappa = x.kappa;
                TSol.E = E;
                TSol.m = m;
                TSol.parameters = parameters;
                Sols = [Sols TSol];
                Mvec = [Mvec m];
            end
%         else
%             Mvec = Mvec(1:end-1);
        end

    end
    %    end
end
if length(Mvec) > kmax - 2
    haltflag = 17;
end

% disp(haltflag)

end
%-----------------------------------
function [Y, YDot, YPred, Lb, parameters, FLAG] = CheckResize(Y,YDot,YPred,parameters, Lb)

FLAG = 0;
x.b = Y(1:Lb);
Lk = length(parameters.sizing.tau);
x.kappa = Y(Lb + (1:Lk));
m = Y(end);
c = reducedtofull(x.b,parameters.sizing, parameters.problem);
npars = parameters;
npars.sizing.tau = x.kappa;
npars.problem.kappa = x.kappa;
if min(abs(x.b)) > 1e-6*max(abs(x.b))
    npars.sizing.K = npars.sizing.K + 1;
end
N = findtensorsize(npars.sizing.K,npars.sizing.tau,npars.problem.SG);
c = settensorsize(c,N);
npars.sizing.N = N;
b = fulltoreduced(c,npars.sizing, npars.problem);

MaxModes = 3000;   % largest symmetry-reduced basis CheckResize will grow to
if length(b) ~= length(x.b) && length(b) < MaxModes
    bYDot = YDot(1:Lb);
    remYDot = YDot((Lb+1):end);
    bYPred = YPred(1:Lb);
    remYPred = YPred((Lb+1):end);
    x.b = b;
    [x,npars] = computezero(x,npars);
    b = x.b;
    if ~any(b)
        % computezero's own "no nonzero modes under symmetry" early exit
        % returns x.b = 0 -- continuing from that would silently restart
        % the walk on the trivial (uniform) solution.
        FLAG = 2;   % empty/collapsed basis -> haltflag 16
        return;
    end
    N_old   = npars.sizing.N;
    tau_old = npars.sizing.tau;   % tau consistent with N_old and with b
    npars.sizing.tau    = x.kappa;
    npars.problem.kappa = x.kappa;
    N = findtensorsize(npars.sizing.K,npars.sizing.tau,npars.problem.SG);
    npars.sizing.N = N;
    if ~isequal(N, N_old)
        % kappa and tau straddle a tensor-size boundary; resize b to new N
        tmp_pars             = npars;
        tmp_pars.sizing.tau  = tau_old;   % pair tau_old with N_old for consistent kredball
        tmp_pars.sizing.N    = N_old;
        c_b = reducedtofull(b, tmp_pars.sizing, tmp_pars.problem);
        c_b = settensorsize(c_b, N);
        b   = fulltoreduced(c_b, npars.sizing, npars.problem);
        if isempty(b)
            FLAG = 2;   % no symmetric modes at new N -> haltflag 16
            return;
        end
        x.b = b;
    end
    Lb = length(b);
    Y = zeros(Lb+Lk+1,1);
    Y(1:Lb) = b;
    Y(Lb+(1:Lk)) = x.kappa;
    Y(end) = m;
    cYDot = reducedtofull(bYDot,parameters.sizing, parameters.problem);
    cYDot = settensorsize(cYDot,N);
    bYDot = fulltoreduced(cYDot,npars.sizing, npars.problem);
    YDot = zeros(Lb+Lk+1,1);
    YDot(1:Lb) = bYDot;
    YDot((Lb+1):end) = remYDot;
    cYPred = reducedtofull(bYPred,parameters.sizing, parameters.problem);
    cYPred = settensorsize(cYPred,N);
    bYPred = fulltoreduced(cYPred,npars.sizing, npars.problem);
    YPred = zeros(Lb+Lk+1,1);
    YPred(1:Lb) = bYPred;
    YPred((Lb+1):end) = remYPred;
    parameters = npars;
elseif length(b) ~= length(x.b)
    % Proposed basis is at/over MaxModes. Previously only lengths >= 5000
    % halted, while 3000 <= length < 5000 fell through every branch: no
    % resize AND no tau update, so the walk carried on silently
    % under-resolved with stale sizing until the basis eventually passed
    % 5000. One cap now, applied consistently.
    FLAG = 1;   % resolution cap -> haltflag 14
else
    parameters.sizing.tau = x.kappa;
    parameters.problem.kappa = x.kappa;
end

end

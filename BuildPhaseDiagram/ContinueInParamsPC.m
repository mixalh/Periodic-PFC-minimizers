function branch = ContinueInParamsPC(x0, parameters, ~, SG, mvals, alphavals, m_save)
% CONTINUEINPARAMS Continue a solution along a path in (m, alpha)
% Inputs:
%   x0         - initial guess (struct)
%   parameters - initial parameters struct
%   E0         - initial energy (not used internally)
%   SG         - space group ID
%   mvals      - vector of mean values (length N)
%   alphavals  - vector of alpha values (length N)
%   m_save     - values of m where solutions should be saved
% Output:
%   branch     - struct array with fields: x, parameters, E, SG

N = length(mvals);
branch_tmp = repmat(struct('x', [], 'parameters', [], 'E', [], 'SG', SG), 1, length(m_save));
saved = false(1, length(m_save));

% Initialize
m_prev = mvals(1);
parameters.problem.mean = m_prev;
parameters.problem.alpha = alphavals(1);
[x_prev, parameters] = computezero(x0, parameters);
% kappa (a real domain-size parameter) can pick up a spurious imaginary
% part here: Base/determineF.m's H (kappa's own residual equation) is,
% unlike determineE.m's analogous E1 term, not wrapped in real() -- so
% computezero's Newton solve (Base, can't touch) solves the complex
% equation H=0 rather than just its real part, and nothing reprojects
% kappa back onto the real axis between steps. NSolve_Cont_M.m guards
% against exactly this (Y=real(Y) after every solve); this hop-walk path
% didn't, letting the drift compound over many chained computezero calls.
x_prev.kappa = real(x_prev.kappa);
E_prev = determineE(x_prev, parameters);

% Save if first point matches any m_save (no break: two targets could
% both coincide with the starting point, e.g. a special_alpha_save_point
% landing exactly on m0)
for j = 1:length(m_save)
    if ~saved(j) && abs(m_prev - m_save(j)) < 1e-10
        branch_tmp(j).x = x_prev;
        branch_tmp(j).parameters = parameters;
        branch_tmp(j).E = E_prev;
        branch_tmp(j).SG = SG;
        saved(j) = true;
        fprintf('SG %d: initial m = %.4g matches m_save(%d)\n', SG, m_prev, j);
    end
end

% Main continuation loop
k=2;
k2ok = true;   % gates whether step 2's result is trusted enough to build on
try
    m_curr = mvals(k);
    a_curr = alphavals(k);

    parameters.problem.mean = m_curr;
    parameters.problem.alpha = a_curr;
    [x_new, parameters, flag] = computezero(x_prev, parameters);
    x_new.kappa = real(x_new.kappa);   % see reprojection note at the first computezero call above
    E = determineE(x_new, parameters);
    % Sol.x = x_new;
    % Sol.parameters = parameters;
    % [NewSol, NewE] = VaryK(Sol);
    % x_new = NewSol.x;
    % parameters = NewSol.parameters;
    % E = NewE;

    if flag ~= 0
        warning('SG %d: Newton failed to converge at step %d (flag = %d), stopping early at m = %.4g.', SG, k, flag, m_curr);
        % Unlike the k=3+ loop below, this step previously had no retry and
        % no break -- a failed Newton solve here got silently propagated
        % forward as x_prev/x_old into k=3, where (if it left b at a
        % different length than the true previous point) QuarterSteps'
        % 2*x_prev.b-x_old.b would crash with a size mismatch. Now actually
        % stops here, as the warning already (mis)claimed.
        k2ok = false;
    end

    if k2ok
        % Save if m crosses or lands on a m_save value
        for j = 1:length(m_save)
            if ~saved(j)
                crossed = (m_prev - m_save(j)) * (m_curr - m_save(j)) < 0;
                landed  = abs(m_curr - m_save(j)) < 1e-10;
                if crossed || landed
                    branch_tmp(j).x = x_new;
                    branch_tmp(j).parameters = parameters;
                    branch_tmp(j).E = E;
                    branch_tmp(j).SG = SG;
                    saved(j) = true;
                end
            end
        end

        % Update state
        x_old = x_prev;
        x_prev = x_new;
        m_prev = m_curr;
        pred = x_new;
    end

catch ME
    warning('SG %d: Continuation failed at step %d: %s', SG, k, ME.message);
    k2ok = false;
end

pred = x_prev;
if k2ok
for k = 3:N
    try
        m_curr = mvals(k);
        a_curr = alphavals(k);

        parameters.problem.mean = m_curr;
        parameters.problem.alpha = a_curr;
        if length(x_prev.b)==length(x_old.b)
            pred.b = 2*x_prev.b-x_old.b;
            pred.kappa = 2*x_prev.kappa-x_old.kappa;
        else
            pred = x_prev;
        end
        [x_new, parameters, flag] = computezero(pred, parameters);
        x_new.kappa = real(x_new.kappa);   % see reprojection note at the first computezero call above
        if length(x_new.b)~=length(pred.b)
            x_prev = x_new;
            x_old = x_new;
            pred = x_new;
        end

        % A single Newton step from the linear-extrapolation predictor can
        % overshoot into the trivial solution's basin even when the
        % nontrivial branch survives to m_curr -- this is a local failure
        % of the coarse predictor, not evidence the branch terminates here.
        % Retry with the same bisected sub-stepping (QuarterSteps) used
        % below for large predictor/corrector mismatches before giving up.
        usedQuarterSteps = false;
        if norm(x_new.b) < 1e-9
            warning('SG %d: Direct step converged to zero at step %d (flag = %d) at m = %.4g; retrying with bisected sub-steps.', SG, k, flag, m_curr);
            parameters.problem.mean = m_prev;
            [x_new, parameters, flag] = QuarterSteps(x_prev, x_old, parameters, m_curr);
            parameters.problem.mean = m_curr;
            usedQuarterSteps = true;
            if length(x_new.b)~=length(pred.b)
                x_prev = x_new;
                x_old = x_new;
                pred = x_new;
            end
            if norm(x_new.b) < 1e-9
                warning('SG %d: Still converged to zero at step %d after bisected sub-steps, stopping early at m = %.4g.', SG, k, m_curr);
                break;
            end
        end

        if ~usedQuarterSteps && (norm(pred.b-x_new.b)/(1+norm(pred.b)) > .00001 || norm(pred.kappa-x_new.kappa)/(1+norm(pred.kappa)) > .00001)
            parameters.problem.mean = m_prev;
            [x_new, parameters, flag] = QuarterSteps(x_prev,x_old,parameters,m_curr);
            parameters.problem.mean = m_curr;
            if length(x_new.b)~=length(pred.b)
                x_prev = x_new;
                x_old = x_new;
                pred = x_new;
            end
            if flag ~= 0
                warning('SG %d: Bisecting steps failed at step %d (flag = %d), at m = %.4g.', SG, k, flag, m_curr);
                % break;
            end
        end
        E = determineE(x_new, parameters);
        % Sol.x = x_new;
        % Sol.parameters = parameters;
        % [NewSol, NewE] = VaryK(Sol);
        % x_new = NewSol.x;
        % parameters = NewSol.parameters;
        % E = NewE;

        if flag ~= 0
            warning('SG %d: Newton failed to converge at step %d (flag = %d), stopping early at m = %.4g.', SG, k, flag, m_curr);
            break;
        end

        % Save if m crosses or lands on a m_save value
        for j = 1:length(m_save)
            if ~saved(j)
                crossed = (m_prev - m_save(j)) * (m_curr - m_save(j)) < 0;
                landed  = abs(m_curr - m_save(j)) < 1e-10;
                if crossed || landed
                    branch_tmp(j).x = x_new;
                    branch_tmp(j).parameters = parameters;
                    branch_tmp(j).E = E;
                    branch_tmp(j).SG = SG;
                    saved(j) = true;
                    % No break: m_save is sorted, and a single step can span
                    % more than one target (especially later in the
                    % continuation, once past the small-m region where
                    % dm_rel_cap keeps steps small) -- breaking here after
                    % the first match silently dropped every other target
                    % that also fell within this step's interval.
                end
            end
        end

        % Update state
        if length(x_prev.b)==length(x_new.b)
            x_old = x_prev;
            x_prev = x_new;
        else
            x_old = x_new;
            x_prev = x_new;
        end

        m_prev = m_curr;

        if all(saved)
            break;
        end

    catch ME
        warning('SG %d: Continuation failed at step %d: %s', SG, k, ME.message);
        break;
    end
end
end



% Pack saved entries into output branch
branch = repmat(struct('x', [], 'parameters', [], 'E', [], 'SG', SG), 1, sum(saved));
k = 0;
for j = 1:length(m_save)
    if saved(j)
        k = k + 1;
        branch(k) = branch_tmp(j);
    end
end

fprintf('SG %d: saved %d of %d target m values (m = %.4g, alpha = %.4g)\n', SG, sum(saved), length(m_save), m_prev, a_curr);

end


%-----------------------------------------------
function [x_new, parameters, flag] = QuarterSteps(x_prev,x_old,parameters, m_curr)

x_predOLD.b = 2*x_prev.b-x_old.b;
x_predOLD.kappa = 2*x_prev.kappa-x_old.kappa;

N = 20;
oldm = parameters.problem.mean;
dm = (m_curr-oldm)/N;

pred = x_prev;


for i=1:N
    % Pre-existing bug: this used to read "oldm + dm" (no i), so every
    % sub-step targeted the SAME point 1/N of the way to m_curr instead of
    % marching incrementally toward it -- QuarterSteps never actually
    % reached m_curr, it just re-solved near the start repeatedly and
    % returned that (silently mismatched against parameters.mean, which
    % the caller then force-sets to m_curr afterward).
    parameters.problem.mean = oldm + i*dm;
    [pred, parameters, flag] = computezero(pred, parameters);
    pred.kappa = real(pred.kappa);   % see reprojection note at ContinueInParamsPC's first computezero call
end

x_new = pred;
if length(x_new.b)==length(x_predOLD.b)
    flag = flag + (norm(x_new.b-x_predOLD.b)/(1+norm(x_predOLD.b)) > .01)/2;
else
    flag = flag + (abs(norm(x_new.kappa - x_predOLD.kappa))/norm(x_predOLD.kappa) > .01)/4;
end

end
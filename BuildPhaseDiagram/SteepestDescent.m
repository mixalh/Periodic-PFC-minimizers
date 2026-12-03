function [xout, Eout, flag, info] = SteepestDescent(x0, parameters, opts)
%STEEPESTDESCENT  Steepest-descent minimiser for the phase-field crystal energy.
%
%   [XOUT, EOUT, FLAG, INFO] = STEEPESTDESCENT(X0, PARAMETERS)
%   minimises the PFC energy E(x) starting from X0.  The gradient of E is
%   computed via DETERMINEF, which returns the Euler-Lagrange residual
%   (= orbit-weighted gradient in the symmetry-reduced Fourier basis).
%
%   For groups with purely real coefficients (parameters.RealGroup == 0),
%   both b and the gradient are real.  For other groups the coefficients
%   are complex; the gradient-descent update then acts on the 2M-dimensional
%   real space via natural complex arithmetic (Re/Im treated separately).
%
%   Convergence is guaranteed by Armijo sufficient-decrease backtracking.
%   Between accepted steps, the step size is grown back gently (by 1/beta^0.5)
%   toward the initial estimate so that aggressive reductions do not persist.
%
%   INPUTS
%     X0         - initial point, struct with fields
%                    .b      symmetry-reduced Fourier coefficients (M x 1)
%                    .kappa  domain-size parameters (J x 1)
%     PARAMETERS - standard parameters struct (problem, sizing, RealGroup)
%     OPTS       - options struct; all fields optional:
%                    MaxIter    max gradient steps             [3000]
%                    TolGrad    stop when |grad E| < TolGrad  [1e-8]
%                    StepInit   initial step size             [auto: 1/L]
%                    c1         Armijo sufficient-decrease    [1e-4]
%                    beta       backtracking factor in (0,1)  [0.5]
%                    StepMin    minimum step size             [1e-15]
%                    MaxLS      max line-search steps         [60]
%                    Verbose    print progress                [false]
%                    PrintFreq  print every n iterations      [100]
%                    Precondition     diagonal (Jacobi) preconditioning of
%                                     the b-block by the linear part's
%                                     per-mode curvature |Lambda_k|; fixes
%                                     slow convergence near bifurcation,
%                                     where the marginal mode's curvature
%                                     (~alpha) is orders of magnitude
%                                     smaller than higher harmonics'  [true]
%                    PrecondFloorRel  relative floor on the preconditioner
%                                     (floor = PrecondFloorRel*max(D)),
%                                     guards against division by ~0  [1e-6]
%
%   OUTPUTS
%     XOUT  - solution struct (.b, .kappa)
%     EOUT  - energy at XOUT
%     FLAG  - 0  converged (|grad| < TolGrad)
%             1  max iterations reached
%             2  line-search failed (step < StepMin)
%     INFO  - struct with fields .niter, .Ehistory, .gradnorm_history,
%             .step_history, .final_step
%
%   EXAMPLE (near the BCC bifurcation, SG 229):
%     parameters.problem = PFCproblemparameters;
%     parameters.problem.SG = 229;
%     parameters.problem.alpha = 1e-3;
%     parameters.problem.mean = 0.005;
%     parameters.problem.fixeddomain = true;
%     parameters.problem.kappa = FindKappa(parameters);
%     parameters.RealGroup = AllReal(229);
%     groupinfo = symmetrycharacteristics(229);
%     parameters.sizing.tau = parameters.problem.kappa;
%     parameters.sizing.K = 4;
%     parameters.sizing.N = findtensorsize(4, parameters.problem.kappa, 229);
%     N = parameters.sizing.N;
%     b0 = 0.01*(rand(size(fulltoreduced(zeros(2*N+1), parameters.sizing, parameters.problem)))-0.5);
%     x0.b = b0;  x0.kappa = parameters.problem.kappa;
%     [xout, Eout, flag] = SteepestDescent(x0, parameters);
%
%   See also FINDMINSD, DETERMINEE, DETERMINEF, FINDKAPPA.

if nargin < 3 || isempty(opts), opts = struct(); end

MaxIter   = sdopt(opts, 'MaxIter',    10000);
TolGrad   = sdopt(opts, 'TolGrad',    1e-8);
c1        = sdopt(opts, 'c1',         1e-4);
beta      = sdopt(opts, 'beta',       0.5);
StepMin   = sdopt(opts, 'StepMin',    1e-15);
MaxLS     = sdopt(opts, 'MaxLS',      60);
Verbose   = sdopt(opts, 'Verbose',    false);
PrintFreq = sdopt(opts, 'PrintFreq',  100);
Precondition    = sdopt(opts, 'Precondition',    true);
PrecondFloorRel = sdopt(opts, 'PrecondFloorRel', 1e-6);

isVarDom = ~parameters.problem.fixeddomain;

% ---- Initialise state ---------------------------------------------------
x = x0;
if ~isfield(x, 'kappa') || isempty(x.kappa)
    x.kappa = parameters.problem.kappa;
end

% Diagonal (Jacobi) preconditioner for the b-block: divides out the
% per-mode linear curvature |Lambda_k| so a single scalar step size no
% longer has to compromise between stiff, strongly-damped modes and the
% near-marginal mode(s) whose slow (O(alpha)) curvature actually governs
% convergence to the nonlinear minimizer close to bifurcation. Computed
% once from the starting kappa (like StepInit below, not refreshed if the
% domain is subsequently allowed to vary).
if Precondition
    D = estimate_diag_precond(x, parameters, PrecondFloorRel);
end

% Auto step: without preconditioning, 1/L where L = Lipschitz constant of
% the quadratic part of grad E (L = max_k |Lambda_k| + 3*sum|b_k|^2). With
% preconditioning, the linear part's curvature is already normalized to
% ~1 per mode by D, so a unit step is the natural starting point and
% Armijo backtracking handles any correction needed from the nonlinear term.
StepInit = sdopt(opts, 'StepInit', []);
if isempty(StepInit)
    if Precondition
        StepInit = 1;
    else
        StepInit = estimate_step(x, parameters);
    end
end
step = StepInit;

E = determineE(x, parameters);
if ~isfinite(E)
    error('SteepestDescent:badInit', 'Initial energy is not finite.');
end

% Pre-allocate history
Ehistory  = nan(MaxIter + 1, 1);
gnormhist = nan(MaxIter,     1);
stephist  = nan(MaxIter,     1);
Ehistory(1) = E;

flag  = 1;       % default: max-iterations
gnorm = Inf;

% =========================================================================
for iter = 1:MaxIter

    % ---- Gradient -------------------------------------------------------
    %   determineF returns [F_b; F_kappa] where
    %     F_b    = orbit .* (Lambda.*c + c^3)(kredball)   = grad_b E
    %     F_kappa(j) = sum(P1 .* Deltakj_j .* c .* cflipped)/2 = grad_kappa E
    g = determineF(x, parameters);

    if isVarDom
        M       = length(x.b);
        g_b     = g(1:M);
        g_kappa = real(g(M+1:end));   % domain equations are real-valued
    else
        g_b     = g;
        g_kappa = zeros(0, 1);
    end

    % Euclidean gradient norm in R^{2M} x R^J.
    % norm() on a complex vector gives sqrt(sum|g_k|^2) = R^{2M} norm. Correct.
    gnorm            = sqrt(real(sum(conj(g_b).*g_b)) + sum(g_kappa.^2));
    gnormhist(iter)  = gnorm;

    if Verbose && (mod(iter-1, PrintFreq) == 0 || iter == 1)
        fprintf('  [SD] iter %5d | E = %+.8e | |g| = %.3e | step = %.2e\n', ...
                iter, E, gnorm, step);
    end

    % ---- Convergence ----------------------------------------------------
    if gnorm < TolGrad
        flag = 0;
        break;
    end

    % ---- Search direction -------------------------------------------------
    % Preconditioned direction p_b = g_b ./ D undoes the per-mode curvature
    % disparity (see ESTIMATE_DIAG_PRECOND); descent is the corresponding
    % directional derivative g^T*[p_b; g_kappa], used below in place of
    % |g|^2 so the Armijo condition stays correct for whichever direction
    % is actually taken.
    if Precondition
        p_b     = g_b ./ D;
        descent = real(sum(conj(g_b) .* p_b)) + sum(g_kappa.^2);
    else
        p_b     = g_b;
        descent = gnorm^2;
    end

    % ---- Armijo backtracking line search --------------------------------
    % Accept if: E_trial <= E - c1 * step * descent
    accepted = false;

    for ls = 1:MaxLS
        % Proposed step: x_new = x - step * p   (p = preconditioned direction)
        b_new = x.b - step * p_b;       % works for real and complex b

        if isVarDom
            kappa_new = x.kappa - step * g_kappa;
            % Reject non-physical domain sizes immediately
            if any(kappa_new <= 0)
                step = step * beta;
                if step < StepMin, break; end
                continue;
            end
        else
            kappa_new = x.kappa;         % domain is fixed; never updated
        end

        x_trial.b     = b_new;
        x_trial.kappa = kappa_new;

        E_trial = determineE(x_trial, parameters);

        if isfinite(E_trial) && E_trial <= E - c1 * step * descent
            accepted = true;
            break;
        end

        step = step * beta;
        if step < StepMin, break; end
    end

    stephist(iter) = step;

    if ~accepted
        flag = 2;
        break;
    end

    % ---- Accept ---------------------------------------------------------
    x = x_trial;
    E = E_trial;
    Ehistory(iter + 1) = E;

    % Warm-start: grow step back toward StepInit after a successful step.
    % Growth by beta^{-0.5} is conservative enough to avoid oscillation.
    step = min(step / sqrt(beta), StepInit);

end % main loop
% =========================================================================

xout = x;
Eout = E;

info.niter             = iter;
info.Ehistory          = Ehistory(1:iter+1);
info.gradnorm_history  = gnormhist(1:iter);
info.step_history      = stephist(1:iter);
info.final_step        = step;

if Verbose
    switch flag
        case 0
            fprintf('  [SD] Converged in %d iters. |g| = %.3e  E = %.6e\n', ...
                    iter, gnorm, Eout);
        case 1
            fprintf('  [SD] Max iters (%d). |g| = %.3e  E = %.6e\n', ...
                    MaxIter, gnorm, Eout);
        case 2
            fprintf('  [SD] Line search failed at iter %d. step = %.2e  E = %.6e\n', ...
                    iter, step, Eout);
    end
end

end % SteepestDescent

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function step0 = estimate_step(x, parameters)
%ESTIMATE_STEP  Estimate 1/L where L is the Lipschitz constant of grad E.
%   Uses the spectral radius of the quadratic part (max_k |Lambda_k|)
%   plus a nonlinear correction 3*||b||^2.

    J = symmetrycharacteristics(parameters.problem.SG).J;
    [~,~,~,~,Deltakj,~,kredball] = counters(parameters.sizing, parameters.problem);

    if parameters.problem.fixeddomain
        kappa = parameters.problem.kappa;
    else
        kappa = x.kappa;
    end

    N      = parameters.sizing.N;
    Dk     = reshape(reshape(Deltakj, [], J) * kappa, 2*N+1);
    Lambda = parameters.problem.linear(Dk, parameters.problem);

    L_quad    = max(abs(Lambda(kredball)));
    L_nonlin  = 3 * real(sum(conj(x.b).*x.b));   % 3||b||^2 from cubic nonlinearity
    L         = L_quad + L_nonlin;

    step0 = 1 / max(L, 1e-6);
end

function D = estimate_diag_precond(x, parameters, floorRel)
%ESTIMATE_DIAG_PRECOND  Per-mode diagonal (Jacobi) preconditioner for the
%   b-block, D_i = orbit_i * |Lambda_i|.  This is exactly the coefficient
%   multiplying c_i in the linear part of the gradient built by DETERMINEF
%   (F = orbit(kredball).*(Lambda.*c)(kredball) + ...), i.e. the diagonal
%   of the Hessian of the quadratic part of E with respect to b.  Dividing
%   g_b by D undoes the disparity between the near-marginal mode(s), whose
%   curvature is ~alpha close to bifurcation, and higher/damped harmonics,
%   whose curvature is O(1): without this rescaling a single global step
%   size is capped by the stiff modes while the physically relevant
%   near-marginal direction converges on the O(1/alpha) timescale that
%   motivated this function.  FLOORREL sets a relative floor
%   (floor = floorRel*max(D)) to guard against division by ~0 for modes
%   sitting numerically exactly at Lambda_i = 0.

    groupinfo = symmetrycharacteristics(parameters.problem.SG);
    J = groupinfo.J;
    [~,~,~,~,Deltakj,~,kredball,symmetry] = counters(parameters.sizing, parameters.problem);
    orbit = groupinfo.order ./ symmetry.stabilizer;

    if parameters.problem.fixeddomain
        kappa = parameters.problem.kappa;
    else
        kappa = x.kappa;
    end

    N      = parameters.sizing.N;
    Dk     = reshape(reshape(Deltakj, [], J) * kappa, 2*N+1);
    Lambda = parameters.problem.linear(Dk, parameters.problem);

    Dvec = orbit(kredball) .* abs(Lambda(kredball));
    Dvec = Dvec(:);
    floorAbs = max(floorRel * max(Dvec), 1e-14);
    D = max(Dvec, floorAbs);
end

function v = sdopt(s, field, default)
%SDOPT  Get field from struct or return default.
    if isfield(s, field)
        v = s.(field);
    else
        v = default;
    end
end

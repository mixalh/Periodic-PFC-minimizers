function ExtendSphereBranchByBootstrap(SG, Opts)
%EXTENDSPHEREBRANCHBYBOOTSTRAP  Fill in missing low-alpha checkpoints for
%   one SG in AlphaStart_Spheres_arclength.mat, where
%   TRACESPHEREBRANCHARCLENGTH.M's own m_path_fn-constrained walk died --
%   confirmed for SG 136 around alpha~0.3065 to be a genuine fold the
%   prescribed m(alpha)=min(m_LB,C*sqrt(alpha)) formula outran, NOT where
%   SG136 itself stops existing (the coexistence curves in
%   CoexistenceCurves.mat already prove real SG136 solutions exist well
%   below that).
%
%   METHOD: bootstrap outward in alpha from the shallowest/deepest
%   already-valid checkpoint, one small step at a time, with NO external
%   m(alpha) formula imposed at all:
%     1. Warm-start Newton (COMPUTEZERO) at the new alpha, m HELD FIXED at
%        the previous checkpoint's own m.
%     2. Locally re-minimize in m via EXTENDINM.M (now also carrying
%        SG136's own branch-switch-tolerance fix, see
%        BUILDMBRANCHESBYALPHA_PSAC.M's HaltOverride* convention),
%        restricted to a NARROW window around the current m (cheap; we
%        already trust this is close to the right branch) -- move to
%        that window's own energy minimizer.
%     3. Repeat until Newton fails to converge at all (the genuine edge
%        of existence) or the master alpha grid's bound is reached.
%
%   This can't "run off the edge" the way a prescribed curve can -- it
%   always follows wherever the branch's own local minimum actually is.
%
%   EXTENDSPHEREBRANCHBYBOOTSTRAP(SG, OPTS) with OPTS fields (defaults):
%     Direction    'down' (default) or 'up' -- which side of the already-
%                  valid range to extend
%     NSubsteps    5 -- sub-steps taken per master-grid alpha gap (only
%                  the grid point itself gets saved); confirmed necessary
%                  for SG136 around alpha~0.285-0.306, where jumping
%                  straight between grid points was too large a step
%     MWindowFrac  0.15  (local re-min window, fraction of current m, each side)
%     NWindow      60    (grid points in that window)
%     KappaImagRelTol    1e-6
%     NewtonResidualTol  1e-6
%     MaxSaneBNorm       50
%     MaxNewtonRetries   5
%     ArclengthFile      'AlphaStart_Spheres_arclength.mat' (resolved
%                        relative to BuildPhaseDiagram/, same as
%                        TRACESPHEREBRANCHARCLENGTH.M's own convention)
%
%   Updates ArclengthFile IN PLACE -- only SG's own branch changes, every
%   other SG (and every already-valid checkpoint of SG itself) is left
%   untouched. Re-run SWAPINARCLENGTHSPHEREBRANCHES.M afterward to splice
%   the result into AlphaStart.mat.
%
%   See also TRACESPHEREBRANCHARCLENGTH, SWAPINARCLENGTHSPHEREBRANCHES,
%   EXTENDINM, BUILDMBRANCHESBYALPHA_PSAC.

if nargin < 2 || isempty(Opts), Opts = struct(); end
Direction          = vpopt(Opts, 'Direction', 'down');
MWindowFrac        = vpopt(Opts, 'MWindowFrac', 0.15);
NWindow            = vpopt(Opts, 'NWindow', 60);
KappaImagRelTol    = vpopt(Opts, 'KappaImagRelTol', 1e-6);
NewtonResidualTol  = vpopt(Opts, 'NewtonResidualTol', 1e-6);
MaxSaneBNorm       = vpopt(Opts, 'MaxSaneBNorm', 50);
MaxNewtonRetries   = vpopt(Opts, 'MaxNewtonRetries', 5);
NSubsteps          = vpopt(Opts, 'NSubsteps', 5);        % sub-steps per master-grid alpha gap --
                                                          % see loop body for why
CollapseTol        = vpopt(Opts, 'CollapseTol', 1e-6);   % norm(x.b) below this = trivial state,
                                                          % NOT a genuine SG136 point -- b=0 is
                                                          % ALWAYS a root of F=0, so Newton
                                                          % "succeeding" there is meaningless

CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
BuildPhaseDiagramDir = fullfile(CodeRoot, 'BuildPhaseDiagram');
ArclengthFile = vpopt(Opts, 'ArclengthFile', fullfile(BuildPhaseDiagramDir, 'AlphaStart_Spheres_arclength.mat'));

%% Load, locate the SG's branch and the gap to fill
AL = load(ArclengthFile, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
SphereBranch = AL.SphereBranch;
alpha_targets = AL.alpha_targets;
RunParamsSpheres = AL.RunParamsSpheres; %#ok<NASGU>

si = find([SphereBranch.SG] == SG, 1);
if isempty(si)
    error('ExtendSphereBranchByBootstrap:noSuchSG', 'SG %d not found in %s.', SG, ArclengthFile);
end
branch = SphereBranch(si).branch;

present = arrayfun(@(e) ~isempty(e.x), branch);
present = present(:);   % force column -- avoids accidental row/column
                         % broadcast into an NxN matrix below
idxvec = (1:numel(present))';
idx_present = find(present);
if isempty(idx_present)
    error('ExtendSphereBranchByBootstrap:empty', 'SG %d has no valid checkpoints at all.', SG);
end

switch Direction
    case 'down'
        idx_edge = idx_present(1);
        idx_to_fill = sort(find(~present & idxvec < idx_edge), 'descend');
    case 'up'
        idx_edge = idx_present(end);
        idx_to_fill = sort(find(~present & idxvec > idx_edge), 'ascend');
    otherwise
        error('ExtendSphereBranchByBootstrap:badDirection', 'Opts.Direction must be ''down'' or ''up''.');
end
fprintf('SG %d: edge checkpoint at alpha=%.6g (index %d); %d checkpoint(s) to fill going %s.\n', ...
    SG, alpha_targets(idx_edge), idx_edge, numel(idx_to_fill), Direction);

if isempty(idx_to_fill)
    fprintf('Nothing to fill -- already complete in this direction.\n');
    return;
end

%% Bootstrap
x_prev = branch(idx_edge).x;
parameters_prev = branch(idx_edge).parameters;
parameters_prev.problem.fixeddomain = false;

% Anchor at the edge's OWN alpha first: the edge checkpoint's m comes from
% TRACESPHEREBRANCHARCLENGTH.M's prescribed m_path_fn curve, not
% necessarily the true local energy minimum in m there -- confirmed
% directly (the very first alpha step collapsed to trivial without this,
% since m_prev wasn't actually sitting in a genuine basin to begin with).
% Re-minimize once, same alpha, before taking any alpha step at all.
[x_anchor, parameters_anchor, anchor_ok] = local_reminimize(x_prev, parameters_prev, ...
    parameters_prev.problem.mean, SG, MWindowFrac, NWindow, CollapseTol);
if anchor_ok
    fprintf('Re-anchored edge point at its own alpha: m %.6g -> %.6g.\n', ...
        parameters_prev.problem.mean, parameters_anchor.problem.mean);
    x_prev = x_anchor;
    parameters_prev = parameters_anchor;
else
    fprintf('Edge point re-anchor found nothing better -- keeping it as-is.\n');
end

n_filled = 0;
stopped = false;
for idx = idx_to_fill(:)'
    alpha_i = alpha_targets(idx);
    alpha_start = parameters_prev.problem.alpha;
    % Sub-step between the previous checkpoint and this one -- jumping
    % straight to the master grid's next alpha was confirmed too large a
    % step in the delicate 0.285-0.306 stretch (Newton gave up after 6
    % grid-sized steps, well short of where CoexistenceCurves.mat's own
    % Curve136_229 proves SG136 genuinely still exists, alpha down to
    % ~0.006). Finer sub-steps cost more Newton solves but only the
    % master grid point itself gets saved.
    alpha_substeps = linspace(alpha_start, alpha_i, NSubsteps + 1);
    alpha_substeps = alpha_substeps(2:end);   % skip alpha_start itself (already have that point)

    x_sub = x_prev;
    parameters_sub = parameters_prev;
    substep_ok = true;
    for alpha_s = alpha_substeps
        m_sub = parameters_sub.problem.mean;

        parameters_try = parameters_sub;
        parameters_try.problem.alpha = alpha_s;
        [x_land, parameters_land, converged] = local_newton_polish(x_sub, parameters_try, ...
            NewtonResidualTol, MaxSaneBNorm, MaxNewtonRetries, KappaImagRelTol, CollapseTol);
        if ~converged
            fprintf('  alpha=%.6g: Newton failed to land (or collapsed to trivial) at sub-step alpha=%.6g -- stopping (genuine edge, or step too large).\n', ...
                alpha_i, alpha_s);
            substep_ok = false;
            break;
        end

        [x_new, parameters_new, reminimized] = local_reminimize(x_land, parameters_land, ...
            m_sub, SG, MWindowFrac, NWindow, CollapseTol);
        if ~reminimized
            x_new = x_land;
            parameters_new = parameters_land;
        end

        if norm(x_new.b) < CollapseTol
            fprintf('  alpha=%.6g: collapsed to trivial at sub-step alpha=%.6g -- stopping (genuine edge).\n', alpha_i, alpha_s);
            substep_ok = false;
            break;
        end

        x_sub = x_new;
        parameters_sub = parameters_new;
    end

    if ~substep_ok
        stopped = true;
        break;
    end

    branch(idx).x = x_sub;
    branch(idx).parameters = parameters_sub;
    branch(idx).E = determineE(x_sub, parameters_sub);
    branch(idx).SG = SG;

    x_prev = x_sub;
    parameters_prev = parameters_sub;
    n_filled = n_filled + 1;
    fprintf('  alpha=%.6g: filled (m=%.6g, E=%+.6e) via %d sub-step(s).\n', ...
        alpha_i, parameters_sub.problem.mean, branch(idx).E, numel(alpha_substeps));
end
if ~stopped
    fprintf('Reached the requested range without stopping.\n');
end

fprintf('\nFilled %d/%d checkpoint(s).\n', n_filled, numel(idx_to_fill));

SphereBranch(si).branch = branch;
save(ArclengthFile, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
fprintf('Updated %s in place (SG %d only; every other SG/checkpoint untouched).\n', ArclengthFile, SG);
fprintf('Next: re-run SwapInArclengthSphereBranches.m to splice this into AlphaStart.mat.\n');

end

%% ========================================================================
function [x_out, parameters_out, found] = local_reminimize(x_in, parameters_in, m_center, SG, window_frac, nwindow, collapse_tol)
%LOCAL_REMINIMIZE  Local m-sweep (EXTENDINM.M) in a narrow window around
%   M_CENTER, same alpha as X_IN/PARAMETERS_IN -- moves to that window's
%   own non-trivial energy minimizer. FOUND=false (X_OUT/PARAMETERS_OUT
%   just echo the input) if the sweep finds nothing or only trivial
%   points, so the caller can fall back to its own already-landed point.
x_out = x_in; parameters_out = parameters_in; found = false;

m_window = max(abs(m_center) * window_frac, 1e-4);
mvec_local = linspace(max(m_center - m_window, 0), m_center + m_window, nwindow);
Sol0.x = x_in;
Sol0.parameters = parameters_in;
if SG == 136
    % Same branch-switch-tolerance fix as BUILDMBRANCHESBYALPHA_PSAC.M's
    % HaltOverride* convention -- SG136's fold can in principle show up
    % even in this narrow local window, not just the full sweep.
    [OutSol, ~, ~] = ExtendinM(Sol0, mvec_local, [2 2], m_window/50, 12, 0.01, 8);
else
    [OutSol, ~, ~] = ExtendinM(Sol0, mvec_local, [2 2], m_window/50);
end
if isempty(OutSol) || isempty(OutSol.Allm)
    return;
end

bnorms = arrayfun(@(s) norm(s.x.b), OutSol.AllSols);
nontrivial = bnorms > collapse_tol;
if ~any(nontrivial)
    return;
end
Ecand = OutSol.AllE;
Ecand(~nontrivial) = Inf;
[~, i_min] = min(Ecand);
x_out = OutSol.AllSols(i_min).x;
parameters_out = OutSol.AllSols(i_min).parameters;
found = true;
end

%% ========================================================================
function [x_out, parameters_out, converged] = local_newton_polish(x_in, parameters_in, tol, max_bnorm, max_retries, kappa_imag_reltol, collapse_tol)
x = x_in;
parameters = parameters_in;
converged = false;
x_out = x_in; parameters_out = parameters_in;
try
    nF = Inf;
    for retry = 1:max_retries
        [x, parameters] = computezero(x, parameters);
        if ~(isfinite(norm(x.b)) && norm(x.b) < max_bnorm)
            return;
        end
        nF = norm(determineF(x, parameters));
        if nF < tol
            break;
        end
    end
    if nF >= tol
        return;
    end
catch
    return;
end
if norm(x.b) < collapse_tol
    return;   % collapsed to the trivial state -- b=0 is ALWAYS a root of
              % F=0, so this is not a genuine point to accept, let alone
              % propagate as next step's warm start
end
if max(abs(imag(x.kappa))) > kappa_imag_reltol * max(abs(x.kappa))
    return;
end
x.kappa = real(x.kappa);
parameters.problem.kappa = x.kappa;
x_out = x;
parameters_out = parameters;
converged = true;
end

%% ========================================================================
function v = vpopt(s, field, default)
if isfield(s, field) && ~isempty(s.(field)); v = s.(field); else; v = default; end
end

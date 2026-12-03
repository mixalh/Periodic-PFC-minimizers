function [MBranch, PlotData, alpha_actual] = BuildOneAlphaMBranchPair(SG1, SG2, AnchorAlpha, Opts)
%BUILDONEALPHAMBRANCHPAIR  Compute a genuinely from-scratch, one-alpha,
%   two-SG MBranch/PlotData pair -- the same per-SG Refine+ExtendinM sweep
%   BuildMBranchesByAlpha_PSAC.m's own inner loop does for every SG at
%   every alpha, just restricted to SG1/SG2 at ONE alpha. Seconds, not the
%   hours a full 313-alpha sweep takes, and needs NO pre-existing
%   MBranch_alpha_*.mat file on disk at all.
%
%   WHY THIS EXISTS: TraceSinglePairCoexistenceCurve.m's original version
%   only worked by reusing whatever MBranch_alpha_*.mat happened to already
%   be sitting on disk near the anchor alpha -- true the first time this was
%   built (years of prior runs had left files there, including a
%   "_pre-spheres" backup), but NOT true for a genuinely clean build with
%   nothing but near-bifurcation starting points and the Wyckoff sphere
%   seeds. This removes that hidden dependency: everything needed is
%   derived from AlphaStart.mat / AlphaStart_Spheres_arclength.mat alone.
%
%   Each SG's own starting checkpoint is pulled from whichever source
%   actually has it (AlphaStart.mat for an ordinary group that's gone
%   through BuildStartingBranches.m; AlphaStart_Spheres_arclength.mat for a
%   sphere SG mid-pipeline, before SwapInArclengthSphereBranches.m has
%   spliced it in) -- auto-detected unless Opts.SG1Source/SG2Source says
%   otherwise. The two SGs generally land on slightly different native
%   alphas (their own checkpoint grids aren't guaranteed to coincide
%   exactly -- see BuildStartingBranches.m's per-SG frac/m_save
%   construction), so whichever SG's nearest-present checkpoint is used as
%   ALPHA_ACTUAL, the OTHER is Newton-landed exactly onto it first (same
%   computezero-retry pattern FillSphereBranchFromCoexistenceCurve.m's own
%   local_newton_polish uses) -- so both SGs' sweeps end up comparable at
%   the identical physical alpha.
%
%   Mirrors BuildMBranchesByAlpha_PSAC.m's own run parameters
%   (mmax_factor/mmax_alpha_divisor/n_mvec/turns/maxDM_divisor and the
%   per-SG Turns/Halt overrides) so the result matches what the full sweep
%   would eventually produce at this alpha -- kept in sync BY HAND; if that
%   script's own defaults change, update OPTS' defaults here too.
%
%   OPTS fields (defaults): AlphaStartFile ('AlphaStart.mat'),
%   SphereArclengthFile ('AlphaStart_Spheres_arclength.mat'), SG1Source/
%   SG2Source ('auto'|'AlphaStart'|'SphereArclength', default 'auto'),
%   mmax_factor (1.3), mmax_alpha_divisor (3), n_mvec (1000), turns ([3 1]),
%   maxDM_divisor (500), kappa_tol (0.2), TurnsOverrideSGs ([223 136 225]), TurnsOverrideTurns
%   ([8 4]), HaltOverrideSGs ([136]), HaltOverrideMismatchTol (12),
%   HaltOverrideMinDsScale (0.01), HaltOverrideBranchSwitchRetryMax (8),
%   NewtonResidualTol (1e-6), MaxSaneBNorm (50), MaxNewtonRetries (5),
%   KappaImagRelTol (1e-6), CollapseTol (1e-6).
%
%   OUTPUT  MBranch, PlotData - 2-entry structs in the exact layout
%           FINDPAIRCROSSINGATALPHA.M expects (as if loaded from a real
%           MBranch_alpha_*.mat), ALPHA_ACTUAL - the common alpha both
%           SGs were actually swept at.
%
%   See also TRACESINGLEPAIRCOEXISTENCECURVE, BUILDMBRANCHESBYALPHA_PSAC,
%   FINDPAIRCROSSINGATALPHA, FILLSPHEREBRANCHFROMCOEXISTENCECURVE.

if nargin < 4 || isempty(Opts), Opts = struct(); end
AlphaStartFile        = vpopt(Opts, 'AlphaStartFile', 'AlphaStart.mat');
SphereArclengthFile   = vpopt(Opts, 'SphereArclengthFile', 'AlphaStart_Spheres_arclength.mat');
SG1Source             = vpopt(Opts, 'SG1Source', 'auto');
SG2Source             = vpopt(Opts, 'SG2Source', 'auto');

mmax_factor           = vpopt(Opts, 'mmax_factor', 1.3);
mmax_alpha_divisor     = vpopt(Opts, 'mmax_alpha_divisor', 3);
n_mvec                = vpopt(Opts, 'n_mvec', 1000);
turns_default         = vpopt(Opts, 'turns', [3 1]);
maxDM_divisor         = vpopt(Opts, 'maxDM_divisor', 500);
kappa_tol             = vpopt(Opts, 'kappa_tol', 0.2);
TurnsOverrideSGs      = vpopt(Opts, 'TurnsOverrideSGs', [223, 136, 225]);
TurnsOverrideTurns    = vpopt(Opts, 'TurnsOverrideTurns', [8 4]);
HaltOverrideSGs                  = vpopt(Opts, 'HaltOverrideSGs', 136);
HaltOverrideMismatchTol          = vpopt(Opts, 'HaltOverrideMismatchTol', 12);
HaltOverrideMinDsScale           = vpopt(Opts, 'HaltOverrideMinDsScale', 0.01);
HaltOverrideBranchSwitchRetryMax = vpopt(Opts, 'HaltOverrideBranchSwitchRetryMax', 8);

NewtonResidualTol  = vpopt(Opts, 'NewtonResidualTol', 1e-6);
MaxSaneBNorm       = vpopt(Opts, 'MaxSaneBNorm', 50);
MaxNewtonRetries   = vpopt(Opts, 'MaxNewtonRetries', 5);
KappaImagRelTol    = vpopt(Opts, 'KappaImagRelTol', 1e-6);
CollapseTol        = vpopt(Opts, 'CollapseTol', 1e-6);

%% Load both source files once (only whichever actually exist)
AS = []; SphereData = [];
if exist(AlphaStartFile, 'file')
    AS = load(AlphaStartFile, 'AlphaBranch');
end
if exist(SphereArclengthFile, 'file')
    SphereData = load(SphereArclengthFile, 'SphereBranch', 'alpha_targets');
end

[x1_0, parameters1_0, alpha1_native] = local_get_checkpoint(SG1, SG1Source, AnchorAlpha, AS, SphereData);
[x2_0, parameters2_0, alpha2_native] = local_get_checkpoint(SG2, SG2Source, AnchorAlpha, AS, SphereData);

%% Common alpha: whichever native checkpoint is closer to AnchorAlpha wins
%  (fewest Newton steps to land the other one onto it).
if abs(alpha1_native - AnchorAlpha) <= abs(alpha2_native - AnchorAlpha)
    alpha_actual = alpha1_native;
    [x1, parameters1] = deal(x1_0, parameters1_0);
    [x2, parameters2, landed] = local_newton_land(x2_0, parameters2_0, alpha_actual, ...
        NewtonResidualTol, MaxSaneBNorm, MaxNewtonRetries, KappaImagRelTol, CollapseTol);
    if ~landed
        error('BuildOneAlphaMBranchPair:landFailed', ...
            'SG %d failed to Newton-land at alpha=%.6g (SG %d''s own native alpha).', SG2, alpha_actual, SG1);
    end
else
    alpha_actual = alpha2_native;
    [x2, parameters2] = deal(x2_0, parameters2_0);
    [x1, parameters1, landed] = local_newton_land(x1_0, parameters1_0, alpha_actual, ...
        NewtonResidualTol, MaxSaneBNorm, MaxNewtonRetries, KappaImagRelTol, CollapseTol);
    if ~landed
        error('BuildOneAlphaMBranchPair:landFailed', ...
            'SG %d failed to Newton-land at alpha=%.6g (SG %d''s own native alpha).', SG1, alpha_actual, SG2);
    end
end

fprintf('BuildOneAlphaMBranchPair: SG(%d,%d) both landed at alpha=%.6g (requested %.6g).\n', ...
    SG1, SG2, alpha_actual, AnchorAlpha);

%% Single-alpha m-sweep, one SG at a time -- mirrors
%  BuildMBranchesByAlpha_PSAC.m's own inner per-SG loop exactly.
m_max = mmax_factor * sqrt(alpha_actual / mmax_alpha_divisor);
mvec = linspace(0, m_max, n_mvec);

SGs = [SG1, SG2];
Xs = {x1, x2};
Params = {parameters1, parameters2};
MBranch = repmat(struct('branch', [], 'SG', [], 'mvec', [], 'E', [], 'haltflag', [], 'kappa_rejected', [], 'fold_cut', []), 1, 2);
PlotData = repmat(struct('Allm', [], 'AllE', []), 1, 2);

for k = 1:2
    Sol = struct('x', Xs{k}, 'parameters', Params{k});
    RefineOut = 1;
    while RefineOut == 1
        RefineOut = local_refine(Sol);
        if RefineOut == 1
            Sol = ExtendinK(Sol, 1);
        end
    end
    turns_k = local_turns_for_sg(SGs(k), TurnsOverrideSGs, TurnsOverrideTurns, turns_default);
    if any(SGs(k) == HaltOverrideSGs)
        [SolOut, EOut, haltflag] = ExtendinM(Sol, mvec, turns_k, m_max/maxDM_divisor, ...
            HaltOverrideMismatchTol, HaltOverrideMinDsScale, HaltOverrideBranchSwitchRetryMax, kappa_tol);
    else
        [SolOut, EOut, haltflag] = ExtendinM(Sol, mvec, turns_k, m_max/maxDM_divisor, [], [], [], kappa_tol);
    end

    MBranch(k).branch = SolOut.AllSols;
    MBranch(k).SG = SGs(k);
    MBranch(k).E = EOut;
    MBranch(k).m = mvec;
    MBranch(k).haltflag = haltflag;
    MBranch(k).kappa_rejected = SolOut.KappaRejected;
    MBranch(k).fold_cut = SolOut.FoldCut;
    PlotData(k).Allm = SolOut.Allm;
    PlotData(k).AllE = SolOut.AllE;
end

end

%% ========================================================================
function [x0, parameters0, alpha_native] = local_get_checkpoint(SG, Source, AnchorAlpha, AS, SphereData)
if strcmpi(Source, 'auto')
    in_alphastart = ~isempty(AS) && any([AS.AlphaBranch.SG] == SG);
    if in_alphastart
        Source = 'AlphaStart';
    elseif ~isempty(SphereData) && any([SphereData.SphereBranch.SG] == SG)
        Source = 'SphereArclength';
    else
        error('BuildOneAlphaMBranchPair:noSuchSG', ...
            'SG %d not found in AlphaStart.mat or AlphaStart_Spheres_arclength.mat.', SG);
    end
end

switch Source
    case 'AlphaStart'
        if isempty(AS)
            error('BuildOneAlphaMBranchPair:noAlphaStart', 'AlphaStart.mat not loaded/found for SG %d.', SG);
        end
        j = find([AS.AlphaBranch.SG] == SG, 1);
        if isempty(j)
            error('BuildOneAlphaMBranchPair:noSuchSG', 'SG %d not found in AlphaStart.mat.', SG);
        end
        branch = AS.AlphaBranch(j).branch;
        present = arrayfun(@(e) ~isempty(e.x), branch);
        idx_present = find(present);
        if isempty(idx_present)
            error('BuildOneAlphaMBranchPair:empty', 'SG %d has no valid checkpoints in AlphaStart.mat.', SG);
        end
        alphas_present = arrayfun(@(e) e.parameters.problem.alpha, branch(idx_present));
        [~, kk] = min(abs(alphas_present - AnchorAlpha));
        idx = idx_present(kk);
        x0 = branch(idx).x;
        parameters0 = branch(idx).parameters;
        alpha_native = parameters0.problem.alpha;

    case 'SphereArclength'
        if isempty(SphereData)
            error('BuildOneAlphaMBranchPair:noSphereData', 'AlphaStart_Spheres_arclength.mat not loaded/found for SG %d.', SG);
        end
        si = find([SphereData.SphereBranch.SG] == SG, 1);
        if isempty(si)
            error('BuildOneAlphaMBranchPair:noSuchSG', 'SG %d not found in AlphaStart_Spheres_arclength.mat.', SG);
        end
        branch = SphereData.SphereBranch(si).branch;
        present = arrayfun(@(e) ~isempty(e.x), branch);
        idx_present = find(present);
        if isempty(idx_present)
            error('BuildOneAlphaMBranchPair:empty', 'SG %d has no valid checkpoints in AlphaStart_Spheres_arclength.mat.', SG);
        end
        alpha_targets = SphereData.alpha_targets;
        [~, kk] = min(abs(alpha_targets(idx_present) - AnchorAlpha));
        idx = idx_present(kk);
        x0 = branch(idx).x;
        parameters0 = branch(idx).parameters;
        alpha_native = parameters0.problem.alpha;

    otherwise
        error('BuildOneAlphaMBranchPair:badSource', 'Unknown source "%s" for SG %d.', Source, SG);
end
end

%% ========================================================================
function [x_out, parameters_out, landed] = local_newton_land(x_in, parameters_in, target_alpha, tol, max_bnorm, max_retries, kappa_imag_reltol, collapse_tol)
% Same computezero-retry pattern as
% FillSphereBranchFromCoexistenceCurve.m's own local_newton_polish.
x = x_in;
parameters = parameters_in;
parameters.problem.fixeddomain = false;
parameters.problem.alpha = target_alpha;
landed = false;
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
    return;
end
if max(abs(imag(x.kappa))) > kappa_imag_reltol * max(abs(x.kappa))
    return;
end
x.kappa = real(x.kappa);
parameters.problem.kappa = x.kappa;
x_out = x;
parameters_out = parameters;
landed = true;
end

%% ========================================================================
function turns_j = local_turns_for_sg(SG, override_sgs, override_turns, default_turns)
if any(SG == override_sgs)
    turns_j = override_turns;
else
    turns_j = default_turns;
end
end

%% ========================================================================
function RefineOut = local_refine(Sol)
% Identical to BuildMBranchesByAlpha_PSAC.m's own (private) Refine.
x = Sol.x;
parameters = Sol.parameters;
RefineOut = 0;
if min(abs(x.b)) > 1e-6*max(abs(x.b))
    RefineOut = 1;
end
if length(x.b) < 6
    RefineOut = 1;
end
if RefineOut == 0
    E0 = determineE(x,parameters);
    c = reducedtofull(x.b,parameters.sizing, parameters.problem);
    parameters.sizing.K = parameters.sizing.K + 1;
    N = findtensorsize(parameters.sizing.K,parameters.sizing.tau,parameters.problem.SG);
    parameters.sizing.N = N;
    c = settensorsize(c,N);
    b = fulltoreduced(c,parameters.sizing, parameters.problem);
    x.b = b;
    E1 = determineE(x,parameters);
    if abs((E1-E0)/(abs(E1)+abs(E0))) > 1e-8
        RefineOut = 1;
    end
end
end

%% ========================================================================
function v = vpopt(s, field, default)
if isfield(s, field) && ~isempty(s.(field)); v = s.(field); else; v = default; end
end

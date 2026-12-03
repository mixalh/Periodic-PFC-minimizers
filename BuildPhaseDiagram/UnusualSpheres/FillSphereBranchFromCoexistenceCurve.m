function FillSphereBranchFromCoexistenceCurve(SG, OtherSG, Opts)
%FILLSPHEREBRANCHFROMCOEXISTENCECURVE  Fill missing low-alpha checkpoints
%   for one SG in AlphaStart_Spheres_arclength.mat using an ALREADY-TRACED
%   two-phase equi-energy curve (CoexistenceCurves.mat) as the source of
%   real, independently-validated SG points -- rather than re-deriving
%   them from scratch via EXTENDSPHEREBRANCHBYBOOTSTRAP.M's cruder
%   Newton-polish-plus-local-reminimize scheme, which was confirmed
%   unstable in SG136's delicate alpha~0.285-0.306 stretch (smaller
%   sub-steps made it WORSE, not better -- a real sign that scheme is
%   fighting something it doesn't model well there).
%
%   NOT CIRCULAR, despite first appearances: the curve's own SG points
%   came from TRACECOEXISTENCECURVE.M's genuine joint (xa,xb,alpha,m)
%   continuation of the coupled Fa=0/Fb=0/Ea=Eb system -- independent of
%   AlphaStart_Spheres_arclength.mat's own (broken, in this range)
%   m_path_fn-constrained walk. It's reusing already-validated data, not
%   assuming the answer.
%
%   FILLSPHEREBRANCHFROMCOEXISTENCECURVE(SG, OTHERSG, OPTS) finds the
%   CoexistenceCurves.mat entry with {SG1,SG2}=={SG,OTHERSG} (either
%   order), and for every alpha_targets checkpoint currently missing from
%   SG's branch, within the curve's own traced alpha range: takes the
%   curve's nearest point, and a quick Newton polish (COMPUTEZERO) lands
%   it EXACTLY on the checkpoint's own alpha (the curve's own points are
%   only at its own continuation steps, not necessarily already on the
%   master grid).
%
%   Checkpoints below/above the curve's OWN alpha range are left for
%   EXTENDSPHEREBRANCHBYBOOTSTRAP.M to mop up afterward -- that scheme's
%   instability showed up specifically in a delicate fold-adjacent
%   stretch; near bifurcation (where any remaining gap should be, once
%   this fills everything the curve covers) it is the easy, well-behaved
%   regime that method was always expected to handle fine.
%
%   OPTS fields (defaults): Direction 'down'|'up' (default 'down'),
%   NewtonResidualTol (1e-6), MaxSaneBNorm (50), MaxNewtonRetries (5),
%   KappaImagRelTol (1e-6), CollapseTol (1e-6), ArclengthFile (resolved
%   the same way EXTENDSPHEREBRANCHBYBOOTSTRAP.M does),
%   CoexistenceCurvesFile ('CoexistenceCurves.mat' in BuildPhaseDiagram/),
%   Curve (a single already-traced curve struct, same layout as one
%   CoexistenceCurves(i) entry -- e.g. from
%   TRACESINGLEPAIRCOEXISTENCECURVE.M -- used INSTEAD of loading
%   CoexistenceCurvesFile when given; lets a Rebuild.m-style pipeline patch
%   SG's gap from a curve traced fresh moments earlier, without needing the
%   whole BuildEquiEnergyCurves.m suite to have already run).
%
%   Updates ArclengthFile IN PLACE -- only SG's own branch changes.
%   Re-run SWAPINARCLENGTHSPHEREBRANCHES.M afterward to splice the result
%   into AlphaStart.mat.
%
%   See also EXTENDSPHEREBRANCHBYBOOTSTRAP, TRACECOEXISTENCECURVE,
%   SWAPINARCLENGTHSPHEREBRANCHES.

if nargin < 3 || isempty(Opts), Opts = struct(); end
Direction          = vpopt(Opts, 'Direction', 'down');
NewtonResidualTol  = vpopt(Opts, 'NewtonResidualTol', 1e-6);
MaxSaneBNorm       = vpopt(Opts, 'MaxSaneBNorm', 50);
MaxNewtonRetries   = vpopt(Opts, 'MaxNewtonRetries', 5);
KappaImagRelTol    = vpopt(Opts, 'KappaImagRelTol', 1e-6);
CollapseTol        = vpopt(Opts, 'CollapseTol', 1e-6);

CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
BuildPhaseDiagramDir = fullfile(CodeRoot, 'BuildPhaseDiagram');
ArclengthFile = vpopt(Opts, 'ArclengthFile', fullfile(BuildPhaseDiagramDir, 'AlphaStart_Spheres_arclength.mat'));
CoexistenceCurvesFile = vpopt(Opts, 'CoexistenceCurvesFile', fullfile(BuildPhaseDiagramDir, 'CoexistenceCurves.mat'));

%% Pick out SG's own side of the (SG,OtherSG) curve -- either a
%  directly-passed curve (Opts.Curve) or one found by scanning
%  CoexistenceCurvesFile, whichever was given.
CurveOverride = vpopt(Opts, 'Curve', []);
found = false;
if ~isempty(CurveOverride)
    C = CurveOverride;
    if C.LandOK && ~isempty(C.AllAlpha)
        if C.SG1 == SG && C.SG2 == OtherSG
            AllX = C.AllXa; ParamsTemplate = C.ParamsTemplateA;
            found = true;
        elseif C.SG2 == SG && C.SG1 == OtherSG
            AllX = C.AllXb; ParamsTemplate = C.ParamsTemplateB;
            found = true;
        end
    end
    if ~found
        error('FillSphereBranchFromCoexistenceCurve:badOverrideCurve', ...
            'Opts.Curve does not match SG(%d,%d) or did not land.', SG, OtherSG);
    end
else
    CC = load(CoexistenceCurvesFile, 'CoexistenceCurves');
    for i = 1:numel(CC.CoexistenceCurves)
        C = CC.CoexistenceCurves(i);
        if ~C.LandOK || isempty(C.AllAlpha)
            continue;
        end
        if C.SG1 == SG && C.SG2 == OtherSG
            AllX = C.AllXa; ParamsTemplate = C.ParamsTemplateA;
            found = true; break;
        elseif C.SG2 == SG && C.SG1 == OtherSG
            AllX = C.AllXb; ParamsTemplate = C.ParamsTemplateB;
            found = true; break;
        end
    end
    if ~found
        error('FillSphereBranchFromCoexistenceCurve:noSuchCurve', ...
            'No CoexistenceCurvesFile entry found for SG(%d,%d).', SG, OtherSG);
    end
end
CurveAlpha = C.AllAlpha;
fprintf('Using Curve SG(%d,%d): %d point(s), alpha in [%.6g, %.6g].\n', ...
    C.SG1, C.SG2, numel(CurveAlpha), min(CurveAlpha), max(CurveAlpha));

%% Load the arclength file, find the gap
AL = load(ArclengthFile, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
SphereBranch = AL.SphereBranch;
alpha_targets = AL.alpha_targets;
RunParamsSpheres = AL.RunParamsSpheres; %#ok<NASGU>

si = find([SphereBranch.SG] == SG, 1);
if isempty(si)
    error('FillSphereBranchFromCoexistenceCurve:noSuchSG', 'SG %d not found in %s.', SG, ArclengthFile);
end
branch = SphereBranch(si).branch;

present = arrayfun(@(e) ~isempty(e.x), branch);
present = present(:);
idxvec = (1:numel(present))';
idx_present = find(present);
if isempty(idx_present)
    error('FillSphereBranchFromCoexistenceCurve:empty', 'SG %d has no valid checkpoints at all.', SG);
end

switch Direction
    case 'down'
        idx_edge = idx_present(1);
        idx_to_fill = sort(find(~present & idxvec < idx_edge), 'descend');
    case 'up'
        idx_edge = idx_present(end);
        idx_to_fill = sort(find(~present & idxvec > idx_edge), 'ascend');
    otherwise
        error('FillSphereBranchFromCoexistenceCurve:badDirection', 'Opts.Direction must be ''down'' or ''up''.');
end
fprintf('SG %d: edge checkpoint at alpha=%.6g (index %d); %d checkpoint(s) missing going %s.\n', ...
    SG, alpha_targets(idx_edge), idx_edge, numel(idx_to_fill), Direction);

%% Fill whatever's within the curve's own alpha range
n_filled = 0;
n_outside = 0;
for idx = idx_to_fill(:)'
    alpha_i = alpha_targets(idx);
    if alpha_i < min(CurveAlpha) || alpha_i > max(CurveAlpha)
        n_outside = n_outside + 1;
        continue;   % outside the curve's own range -- leave for the bootstrap script
    end

    [~, k_near] = min(abs(CurveAlpha - alpha_i));
    x_warm = AllX(k_near);
    parameters_try = ParamsTemplate;
    parameters_try.problem.fixeddomain = false;
    parameters_try.problem.alpha = alpha_i;
    parameters_try.problem.mean  = C.AllM(k_near);
    parameters_try.problem.kappa = x_warm.kappa;

    [x_land, parameters_land, converged] = local_newton_polish(x_warm, parameters_try, ...
        NewtonResidualTol, MaxSaneBNorm, MaxNewtonRetries, KappaImagRelTol, CollapseTol);
    if ~converged
        fprintf('  alpha=%.6g: Newton failed to land exactly from the curve''s nearest point (alpha=%.6g) -- skipping.\n', ...
            alpha_i, CurveAlpha(k_near));
        continue;
    end

    branch(idx).x = x_land;
    branch(idx).parameters = parameters_land;
    branch(idx).E = determineE(x_land, parameters_land);
    branch(idx).SG = SG;
    n_filled = n_filled + 1;
    fprintf('  alpha=%.6g: filled from curve point at alpha=%.6g (m=%.6g, E=%+.6e).\n', ...
        alpha_i, CurveAlpha(k_near), parameters_land.problem.mean, branch(idx).E);
end

fprintf('\nFilled %d/%d checkpoint(s) from the curve; %d outside its alpha range (left for the bootstrap script).\n', ...
    n_filled, numel(idx_to_fill), n_outside);

SphereBranch(si).branch = branch;
save(ArclengthFile, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
fprintf('Updated %s in place (SG %d only; every other SG/checkpoint untouched).\n', ArclengthFile, SG);
if n_outside > 0
    fprintf('Next: run ExtendSphereBranchByBootstrap(%d, struct(''Direction'',''%s'')) for the remaining %d checkpoint(s)\n', ...
        SG, Direction, n_outside);
    fprintf('(should be the easy, near-bifurcation regime that method was always expected to handle well).\n');
else
    fprintf('Next: re-run SwapInArclengthSphereBranches.m to splice this into AlphaStart.mat.\n');
end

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
    return;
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

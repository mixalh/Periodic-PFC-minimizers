function [Sol, E, haltflag] = ExtendinM(Sol0,mvec, turns, maxDM, MismatchTol, MinDsScale, BranchSwitchRetryMax, KappaTol)
%ExtendinM  ... MismatchTol/MinDsScale/BranchSwitchRetryMax are passed
%   straight through to CONTMPA.M (see its own header) -- added for
%   SG136's genuine fold around alpha~0.67-0.705; left empty/default for
%   every other SG, unchanged behavior.
%
%   KappaTol (default 0.2): points on fold-connected sheets whose kappa
%   differs from the starting segment's kappa at the same m by more than
%   this (max-component |log| ratio) are rejected from the envelope E and
%   dropped from Sol -- see KAPPACONTINUITYMASK.M. Inf restores the old
%   behavior (every sheet competes).
%
%   Each sweep is also cut at its first fold with E > 0 in each direction
%   from the start (POSITIVEFOLDMASK.M): past the fold that ends the phase
%   beyond its uniform crossing, ContMPA wanders onto sheets that are not
%   the pure phase and can undercut it near the uniform boundary.

Sol = [];
E = [];
haltflag = -2;
if ~exist('turns','var') || isempty(turns)
    turns = 0;
end

if ~exist('maxDM','var') || isempty(maxDM)
    maxDM = (max(mvec)-min(mvec))/100;
end
if ~exist('MismatchTol','var')
    MismatchTol = [];
end
if ~exist('MinDsScale','var')
    MinDsScale = [];
end
if ~exist('BranchSwitchRetryMax','var')
    BranchSwitchRetryMax = [];
end
if ~exist('KappaTol','var') || isempty(KappaTol)
    KappaTol = 0.2;
end

mbound(1) = min(mvec);
mbound(2) = max(mvec);

if min(turns < 0)
    Sol = Sol0;
    haltflag = -1;
else
    [Sol, haltflag] = ContMPA(Sol0, mbound, turns, maxDM, MismatchTol, MinDsScale, BranchSwitchRetryMax);
end

m = Sol.Allm;
EE = Sol.AllE;
N = length(m);

% ---- Kappa-continuity mask (see KAPPACONTINUITYMASK.M) ----
% Reject points on sheets reached through folds whose kappa differs from
% the starting segment's kappa at the same m by more than KappaTol --
% large-cell (most plausibly phase-separated) states that otherwise
% undercut the pure phase in the min-over-segments envelope below.
% Rejected points are dropped from Sol (so MBranch.branch/PlotData never
% offer them to FIND_ALL_MINIMUM_CROSSINGS.M either); their m/E/kappa are
% kept in Sol.KappaRejected for diagnostics. KappaTol = Inf disables.
keep = true(1, N);
Sol.KappaRejected = struct('m', [], 'E', [], 'kappa', [], 'dev', [], 'tol', KappaTol);
Sol.FoldCut = struct('m', [], 'E', [], 'cut', [NaN NaN]);
if N >= 3
    Kall = cell2mat(arrayfun(@(s) s.x.kappa(:), Sol.AllSols, 'UniformOutput', false));
    k0 = Sol0.x.kappa(:);
    [~, istart] = min(abs(m - Sol0.parameters.problem.mean) + sum(abs(Kall - k0), 1));
    % 1. cut at the first E>0 fold each way (see POSITIVEFOLDMASK.M)
    [keepF, finfo] = PositiveFoldMask(m, EE, istart);
    Sol.FoldCut = struct('m', m(~keepF), 'E', EE(~keepF), 'cut', finfo.cut);
    % 2. kappa continuity on what is left
    if isfinite(KappaTol)
        [keepK, kdev] = KappaContinuityMask(m, Kall, istart, KappaTol);
    else
        keepK = true(1, N); kdev = zeros(1, N);
    end
    rejK = keepF & ~keepK;
    if any(rejK)
        Sol.KappaRejected.m = m(rejK);
        Sol.KappaRejected.E = EE(rejK);
        Sol.KappaRejected.kappa = Kall(:, rejK);
        Sol.KappaRejected.dev = kdev(rejK);
    end
    keep = keepF & keepK;
end

% Lowest energy over all segments, on the fixed grid. NaN where no kept
% segment reaches -- NOT a fake 0: determineE.m normalizes so the uniform
% state has E=0 exactly, so a computed E~=0 is real physics and must not be
% confused with "never computed". find_all_minimum_crossings.m treats NaN as
% "exclude this SG from competition at this m".
E = BranchEnergyEnvelope(m, EE, keep, mvec);

% Drop rejected points from the returned path, so callers saving
% Sol.AllSols/Allm/AllE (MBranch.branch, PlotData) never see them.
if any(~keep)
    Sol.AllSols = Sol.AllSols(keep);
    Sol.Allm = Sol.Allm(keep);
    Sol.AllE = Sol.AllE(keep);
    if isfield(Sol, 'Allnu') && numel(Sol.Allnu) == N
        Sol.Allnu = Sol.Allnu(keep);
    end
end
% Sol.E = E;
% plot(mvec,E,'--');
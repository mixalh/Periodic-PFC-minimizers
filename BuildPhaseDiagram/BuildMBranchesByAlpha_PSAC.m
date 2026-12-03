% For each target alpha, load initial conditions from AlphaStart.mat,
% and continue in m (with fixed alpha) using pseudo-arclength continuation.
clearvars;
clc;
addpath(genpath(pwd));
load AlphaStart.mat  % loads AlphaBranch

n_alpha = length(AlphaBranch(1).branch);
alpha_targets = zeros(n_alpha,1);
for i=1:n_alpha
    alpha_targets(i) = AlphaBranch(1).branch(i).parameters.problem.alpha;
end
Nsg = length(AlphaBranch);

% ---- Reproducibility: named run parameters (previously hardcoded inline) ----
mmax_factor        = 1.3;    % m_max = mmax_factor * sqrt(alpha / mmax_alpha_divisor)
mmax_alpha_divisor = 3;
n_mvec             = 1000;   % resolution of the fixed m-grid each branch is interpolated onto
turns              = [3 1];  % ExtendinM/ContMPA turning-point cap [forward, backward] -- default
maxDM_divisor      = 500;    % ExtendinM max arclength step = m_max / maxDM_divisor
kappa_tol          = 0.2;    % ExtendinM/KappaContinuityMask: reject fold-connected sheets whose kappa
                             % differs from the start segment's at the same m by more than this (|log| ratio)

% Per-SG turning-point override: CheckCrossingCurveDirection.m found the
% 223-vs-(-17) and 223-vs-225 crossing curves zigzagging in alpha (16 and
% 11 sign changes in dm/dalpha respectively), while 136-vs-(-17) and
% 223-vs-136 are perfectly monotonic -- i.e. 223 (and its 225 crossing
% partner) specifically, not every SG, show inconsistency across
% independently-computed alphas. Suspected cause: 223 has a second,
% competing branch nearby in m that ExtendinM's own turning-point search
% (within ONE alpha's sweep) doesn't currently have the budget to reach,
% so which branch ends up in the envelope-min E(m) depends on which one
% the hop-seeded anchor (MergeUnusualSpheresIntoAlphaBranch.m) happened to
% start closest to -- inconsistent alpha to alpha. If the two branches ARE
% connected by a fold reachable within a single alpha's own sweep, a much
% bigger turning-point budget lets ExtendinM's existing min-over-segments
% envelope (see ExtendinM.m) find and keep the lower one on its own, at
% EVERY alpha independently, with no cross-alpha machinery needed at all.
% Left at the default for every other SG (bounded extra cost: only these
% three get the bigger budget, and only turning points actually
% encountered cost anything -- this is not an unconditional cost increase
% for them either).
TurnsOverrideSGs   = [223, 136, 225];
TurnsOverrideTurns = [8 4];   % vs. the default [3 1]

% SG136 also has a genuine double-fold in m around alpha~0.67-0.705
% (confirmed directly from PlotData's raw per-step trace: m walks down,
% back up past its start, then down again) that ContMPA.m's own
% "Branch switching?" guard was killing outright -- it gave up the FIRST
% time it got stuck at its floor step size, before the turn-count budget
% above ever got a chance to matter. See CONTMPA.M's header for what each
% of these does; left at the function's own defaults (4, 1, 0 -- i.e.
% today's unchanged behavior) for every other SG.
% Confirmed directly at alpha=0.68060433 (the complete-dropout case):
% (MismatchTol,MinDsScale,RetryMax) = (4,1,0) [no override] -> 0/1000
% valid points; (8,0.1,5) -> 74/1000; (12,0.01,8) -> 149/1000. Still not
% the ~430/1000 a healthy neighboring alpha gets, but a real, repeatable
% improvement each time the override is pushed harder -- using the
% strongest tested setting for now.
HaltOverrideSGs                  = [136];
HaltOverrideMismatchTol          = 12;    % vs. default 4
HaltOverrideMinDsScale           = 0.01;  % vs. default 1 (allows a 100x finer floor step)
HaltOverrideBranchSwitchRetryMax = 8;     % vs. default 0

AlphaStartInfo = dir('AlphaStart.mat');  % provenance: which AlphaStart.mat this run used
Provenance     = get_run_provenance();

disp('starting the parallel loop')

parfor idx_a = 1:n_alpha
    alpha_i = alpha_targets(idx_a);
    filename = sprintf('MBranch_alpha_%.8f.mat', alpha_i);
    refined_filename = sprintf('MBranch_alpha_%.8f_refined.mat', alpha_i);
    % isfile(), not exist(...,'file') -- exist() searches the WHOLE MATLAB
    % path, and Rebuild.m's addpath(genpath(CodeRoot)) (CodeRoot = the repository root, the
    % parent of this folder) keeps that path contaminated with 304 stray
    % OLD (Oct 14, pre every fix this session) MBranch_alpha_*.mat files
    % sitting loose directly in the repository root for the whole run. exist() matched
    % 304/313 target alphas against those by filename and "skipped" them as
    % already done without ever touching real data -- confirmed directly:
    % exactly 304 skipped + 9 actually computed = 313. isfile() only checks
    % pwd (this folder), so a same-named file elsewhere on path can't
    % false-positive a skip.
    if isfile(filename) || isfile(refined_filename)
        fprintf('--- Skipping alpha = %.8f (data already exists) ---\n', alpha_i);
        continue;
    end
    m_max = mmax_factor * sqrt(alpha_i / mmax_alpha_divisor);
    mvec = linspace(0, m_max, n_mvec);
    fprintf('--- Processing alpha = %.8f ---\n', alpha_i);
    % Pre-allocate MBranch correctly (optional but cleaner)
    MBranch = repmat(struct('branch', [], 'SG', [], 'mvec', [], 'E',[], 'haltflag', [], 'kappa_rejected', [], 'fold_cut', []), 1, Nsg);
    PlotData = repmat(struct('Allm', [], 'AllE', []), 1, Nsg);
    Sols = repmat(struct('x',[],'parameters',[]),1,Nsg);
    OutSols = repmat(struct('Sol',[],'E',[]),1,Nsg);
    active = false(1, Nsg);
    HaltFlags = cell(1, Nsg);
    for j = 1:Nsg
        if isempty(AlphaBranch(j).branch) || idx_a > length(AlphaBranch(j).branch) || isempty(AlphaBranch(j).branch(idx_a).x)
            fprintf('Branch %d (SG %d) not available at alpha = %.8f, skipping\n', ...
                j, AlphaBranch(j).SG, alpha_i);
            continue;
        end
        active(j) = true;
        Sols(j).x = AlphaBranch(j).branch(idx_a).x;
        Sols(j).parameters = AlphaBranch(j).branch(idx_a).parameters;
        RefineOut = 1;
        while RefineOut == 1
            RefineOut = Refine(Sols(j));
            if RefineOut == 1
                Sols(j) = ExtendinK(Sols(j), 1);
            end
        end
        disp(['When j = ', num2str(j), ' K = ', ...
            num2str(Sols(j).parameters.sizing.K),' and lb = ', ...
            num2str(length(Sols(j).x.b))]);
        turns_j = local_turns_for_sg(AlphaBranch(j).SG, TurnsOverrideSGs, TurnsOverrideTurns, turns);
        if any(AlphaBranch(j).SG == HaltOverrideSGs)
            [OutSols(j).Sol, OutSols(j).E, haltflag] = ExtendinM(Sols(j), mvec, turns_j, m_max/maxDM_divisor, ...
                HaltOverrideMismatchTol, HaltOverrideMinDsScale, HaltOverrideBranchSwitchRetryMax, kappa_tol);
        else
            [OutSols(j).Sol, OutSols(j).E, haltflag] = ExtendinM(Sols(j), mvec, turns_j, m_max/maxDM_divisor, ...
                [], [], [], kappa_tol);
        end
        HaltFlags{j} = haltflag;
    end
    if ~any(active)
        fprintf('No branches available at alpha = %.8f, skipping save\n', alpha_i);
        continue;
    end
    for j=1:Nsg
        if ~active(j)
            MBranch(j).SG = AlphaBranch(j).SG;
            continue;
        end
        MBranch(j).branch = OutSols(j).Sol.AllSols;
        MBranch(j).SG = AlphaBranch(j).SG;
        MBranch(j).E = OutSols(j).E;
        MBranch(j).m = mvec;
        MBranch(j).haltflag = HaltFlags{j};  % [fwd, bwd] exit codes from ContMPA -- see ContMPA.m for meanings
        MBranch(j).kappa_rejected = OutSols(j).Sol.KappaRejected;  % m/E/kappa of points dropped by KappaContinuityMask
        MBranch(j).fold_cut = OutSols(j).Sol.FoldCut;  % m/E of points past the first E>0 fold (PositiveFoldMask)
        PlotData(j).Allm = OutSols(j).Sol.Allm;
        PlotData(j).AllE = OutSols(j).Sol.AllE;
        % Diagnostic: check immediately after assignment
        if MBranch(j).SG ~= AlphaBranch(j).SG
            fprintf('BUG at j=%d: wrote SG=%d but read back SG=%d\n', ...
                j, AlphaBranch(j).SG, MBranch(j).SG);
        end
    end
    fprintf('alpha=%.8f SGs saved: %s\n', alpha_i, mat2str([MBranch.SG]));

    RunParams = struct( ...
        'mmax_factor', mmax_factor, ...
        'mmax_alpha_divisor', mmax_alpha_divisor, ...
        'n_mvec', n_mvec, ...
        'turns', turns, ...
        'maxDM_divisor', maxDM_divisor, ...
        'kappa_tol', kappa_tol, ...
        'positive_fold_cut', true, ...
        'm_max', m_max, ...
        'AlphaStartFile', AlphaStartInfo, ...
        'Provenance', Provenance);

    parsaver(alpha_i,MBranch,PlotData,RunParams);
    disp(['Completed alpha = ', num2str(alpha_i),' and ', num2str(idx_a/n_alpha), ' done' ]);
end

%-----------------------------------
function parsaver(alpha_i, MBranch, PlotData, RunParams)

% Sanity check: no duplicate SGs
sgs = [MBranch.SG];
if length(sgs) ~= length(unique(sgs))
    fprintf('ERROR: duplicate SGs at alpha=%.8f: %s\n', alpha_i, mat2str(sgs));
    error('Duplicate SG entries detected — not saving corrupted data.');
end

has_full  = arrayfun(@(s) ~isempty(s.branch), MBranch);
has_plot  = arrayfun(@(s) ~isempty(s.Allm),   PlotData);
fprintf('  Full solutions: %d branch(es).  PlotData only: %d branch(es).\n', ...
        sum(has_full), sum(has_plot & ~has_full));

filename = sprintf('MBranch_alpha_%.8f.mat', alpha_i);
save(filename, 'MBranch', 'PlotData', 'RunParams');
fprintf('Saved %s\n', filename);

end
%-----------------------------------
function turns_j = local_turns_for_sg(SG, override_sgs, override_turns, default_turns)
% Plain array lookup rather than containers.Map, purely so this stays an
% ordinary (non-handle) value parfor can broadcast to every worker without
% any question about Map copy semantics across workers.
if any(SG == override_sgs)
    turns_j = override_turns;
else
    turns_j = default_turns;
end
end

%-----------------------------------
function RefineOut = Refine(Sol)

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
% BuildStartingBranches.m
% clearvars;
addpath(genpath(pwd));

load RefinedSols;

% ---- Reproducibility: named run parameters (previously hardcoded inline) ----
% frac (the path's alpha = frac*m^2 curve) used to be a single hardcoded
% constant (12) shared by every solution -- but solutions from FindMinByType/
% FindMinByTypeMultiM live on alpha = 18*m^2 (see FindMinSD.m, mtoalpha_factor
% in FindMinByTypeMultiM.m). That mismatch made this script recompute a WRONG
% starting m for every solution (sqrt(alpha/12) instead of the solution's true
% mean), confirmed directly: for alpha=1.8e-5, sqrt(alpha/12)=0.0012247, not
% the true m=0.001. Now derived per-solution from its own stored (alpha, mean)
% inside the loop below, which is exact by construction regardless of which
% curve convention any upstream driver used.
ds           = 0.001;   % base step (see dm_rel_cap below for the small-m fix)
dm_rel_cap   = 0.1;      % cap each step at this fraction of the CURRENT m,
                          % in addition to the existing adaptive term. Without
                          % this, ds=0.001 is applied almost undiminished at
                          % small m (the adaptive denominator is ~1 there), so
                          % starting near bifurcation (m0~0.001) the very
                          % first step is ~82% of m0 itself -- confirmed as
                          % the cause of every space group failing identically
                          % at step 2. The cap only binds close to bifurcation;
                          % once m grows enough that dm_rel_cap*m exceeds the
                          % old fixed ds, behavior reverts to the original,
                          % already-validated formula.
N_save     = 250;                       % number of evenly-spaced save points per branch
special_alpha_save_points = [.30125 .3122 .3145 .316 .318 .3195 .4515  0.599229665 .6815 .683 .812 .814 .816 .829 .835 .845 .85 .9085 .906 .91125 .9678 .9655]; % extra saved alphas near known transitions

RefinedSolsInfo = dir('RefinedSols.mat');  % provenance: which RefinedSols.mat this run used
Provenance      = get_run_provenance();

Nsg = length(BestSols);

% frac is now derived per-solution (see inside the loop below); recorded
% here per-SG for provenance since it's no longer a single shared constant.
fracPerSG = arrayfun(@(s) s.parameters.problem.alpha / s.parameters.problem.mean^2, BestSols);

AlphaBranch = repmat(struct('branch', [], 'SG', []), 1, Nsg);

parfor j = 1:Nsg
    try
        x0 = BestSols(j).x;
        parameters = BestSols(j).parameters;
        E0 = BestSols(j).E;
        SG = BestSols(j).SG;

        % Start from current (m0, alpha0)
        m0 = parameters.problem.mean;

        % Derive this solution's own path constant so that alpha0 =
        % frac*m0^2 exactly -- see note above on why a shared hardcoded
        % frac silently mislocated the true starting point.
        frac = parameters.problem.alpha / m0^2;

        % Build mvec from current m0
        mvec = zeros(1, 50000);
        mvec(1) = m0;

        for i = 2:length(mvec)
            dm = ds / sqrt(1 + 48 * frac * mvec(i - 1)^2);
            dm = min(dm, dm_rel_cap * mvec(i - 1));
            mvec(i) = mvec(i - 1) + dm;
            alpha_tmp = frac * mvec(i)^2;
            if alpha_tmp >= 1
                mvec = mvec(1:i);
                break;
            end
        end

        alphavec = frac * mvec.^2;
        alphavec = alphavec / max(alphavec);  % Normalize to [0,1]
        alphavec(alphavec <= parameters.problem.alpha) = [];
        alphavec(1) = parameters.problem.alpha;
%        alphavec(end+1) = 2*alphavec(end) - alphavec(end-1);
        mvec = sqrt(alphavec / frac);

        % Define save points
        dN = floor(length(mvec) / N_save);
        m_save = mvec(1:dN:end);m_save = unique([m_save mvec(end)]);
        % unique() (not just sort()) -- the baseline grid and the hardcoded
        % special_alpha_save_points can land on/near the same point, which
        % without dedup produced duplicate save slots that converge to the
        % identical continued state (confirmed: AlphaStart.mat had 4 exact
        % duplicate alpha values on SG(1)'s own branch).
        m_save = unique([m_save sqrt((special_alpha_save_points)/frac)]);

        % Continue along curve
        branch = ContinueInParamsPC(x0, parameters, E0, SG, mvec, alphavec, m_save);

        AlphaBranch(j).branch = branch;
        AlphaBranch(j).SG = SG;

    catch ME
        fprintf('SG %d failed: %s\n', BestSols(j).SG, ME.message);
        AlphaBranch(j).branch = [];
        AlphaBranch(j).SG = BestSols(j).SG;
    end
end

% Save result
RunParams = struct('fracPerSG', fracPerSG, 'ds', ds, 'dm_rel_cap', dm_rel_cap, ...
    'N_save', N_save, 'special_alpha_save_points', special_alpha_save_points, ...
    'RefinedSolsFile', RefinedSolsInfo, 'Provenance', Provenance);

save('AlphaStart.mat', 'AlphaBranch', 'RunParams');
fprintf('Saved AlphaStart.mat with AlphaBranch\n');
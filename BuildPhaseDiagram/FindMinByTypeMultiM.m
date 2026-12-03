% FindMinByTypeMultiM.m
% Driver: run FindMinByType at several small m values (each paired with its
% "half the critical mean" alpha, alpha = 18*m^2 -- see FindMinSD.m /
% README.md), continue every found profile onto one common target m, then
% keep only the lowest-energy solution per space group at that point.
%
% Rationale: near bifurcation, FindMinSD's random-restart steepest descent
% can turn up different structures depending on exactly which m/alpha it
% starts from. Searching at several m values and reconciling everything onto
% one comparison point gives broader coverage than a single FindMinByType
% call, while still producing a RefinedSols.mat-compatible result for
% BuildStartingBranches.
%
% NOTE: FindMinByType.m unconditionally overwrites RefinedSols.mat at the end
% of every call, so RefinedSols.mat will flicker through each m_values(k)'s
% individual result while this script runs -- harmless, since this script
% keeps each run's BestSols in memory (AllRuns) rather than reloading from
% disk, and only writes its own combined RefinedSols.mat at the very end.

clear;
addpath(genpath(pwd));

%% Options
m_values             = [1e-4, 1e-3, 1e-2];  % m values to search at
m_target             = 1e-3;                 % common comparison point
mtoalpha_factor       = 18;                   % alpha = mtoalpha_factor * m^2
                                               % (the "half critical mean" curve
                                               % m = sqrt(2*alpha)/3/2 <=> alpha = 18*m^2)
steps_per_decade      = 15;                   % continuation steps per decade of |m| traversed
                                               % (was a flat 5 steps regardless of distance; a
                                               % marginal/weak candidate moved 10x in m over only
                                               % 5 steps can overshoot into the trivial solution's
                                               % basin -- see ContinueInParamsPC's zero-collapse
                                               % retry, which this complements)
opts                  = struct();             % passed to FindMinByType -> FindMinSD
sd_opts               = struct();             % passed to FindMinByType -> FindMinSD -> SteepestDescent
DoVerifyFinal         = true;                 % re-verify (checksol) after continuation to m_target
                                               % (continuation invalidates any proof from the origin m)
VerifyOptsFinal       = struct();             % opts for that final VerifyStartingProfiles call

alpha_of_m   = @(mm) mtoalpha_factor * mm.^2;
m_target_tol = 1e-12 * max(1, m_target);      % tolerance for "already at target"

Provenance = get_run_provenance();

%% Stage 0 at each m
AllRuns = struct('m', {}, 'alpha', {}, 'BestSols', {});
for k = 1:numel(m_values)
    m_k = m_values(k);
    alpha_k = alpha_of_m(m_k);
    fprintf('\n%s\nFindMinByType at m = %.4e (alpha = %.4e)\n%s\n', ...
        repmat('#',1,60), m_k, alpha_k, repmat('#',1,60));
    [~, ~, BestSols_k] = FindMinByType(alpha_k, m_k, opts, sd_opts);
    AllRuns(k).m = m_k;
    AllRuns(k).alpha = alpha_k;
    AllRuns(k).BestSols = BestSols_k;
end

%% Flatten every candidate from every run into one list, tagging its origin
AllCandidates = struct('SG', {}, 'x', {}, 'parameters', {}, 'E', {}, ...
    'origin_m', {}, 'origin_alpha', {});
for k = 1:numel(AllRuns)
    BestSols_k = AllRuns(k).BestSols;
    for j = 1:numel(BestSols_k)
        n = numel(AllCandidates) + 1;
        AllCandidates(n).SG           = BestSols_k(j).SG;
        AllCandidates(n).x            = BestSols_k(j).x;
        AllCandidates(n).parameters   = BestSols_k(j).parameters;
        AllCandidates(n).E            = BestSols_k(j).E;
        AllCandidates(n).origin_m     = AllRuns(k).m;
        AllCandidates(n).origin_alpha = AllRuns(k).alpha;
    end
end

if isempty(AllCandidates)
    error('FindMinByType returned no candidates at any of the requested m values.');
end

fprintf('\n%s\nMoving %d candidate(s) to the common target m = %.4e (alpha = %.4e)...\n%s\n', ...
    repmat('#',1,60), numel(AllCandidates), m_target, alpha_of_m(m_target), repmat('#',1,60));

%% Move every profile onto the common target (m_target, alpha_target) via
%  a short pseudo-arclength continuation, staying on the alpha = 18*m^2 curve
%  the whole way rather than jumping straight there.
Ncand = numel(AllCandidates);
Moved = repmat(struct('SG', [], 'x', [], 'parameters', [], 'E', [], ...
    'origin_m', [], 'ok', false), 1, Ncand);

parfor n = 1:Ncand
    SG          = AllCandidates(n).SG;
    x0          = AllCandidates(n).x;
    parameters0 = AllCandidates(n).parameters;
    E0          = AllCandidates(n).E;
    m_k         = AllCandidates(n).origin_m;

    if abs(m_k - m_target) < m_target_tol
        % Already at the target: no continuation needed.
        Moved(n) = struct('SG', SG, 'x', x0, 'parameters', parameters0, ...
            'E', E0, 'origin_m', m_k, 'ok', true);
        continue;
    end

    try
        n_steps_k = max(1, round(steps_per_decade * abs(log10(m_target / m_k))));
        mvals     = linspace(m_k, m_target, n_steps_k + 1);
        alphavals = alpha_of_m(mvals);
        branch = ContinueInParamsPC(x0, parameters0, E0, SG, mvals, alphavals, m_target);

        if isempty(branch) || isempty(branch(end).x)
            fprintf('  SG %4d: continuation from m=%.4e to m=%.4e did not reach the target.\n', ...
                SG, m_k, m_target);
            Moved(n) = struct('SG', SG, 'x', [], 'parameters', [], 'E', NaN, ...
                'origin_m', m_k, 'ok', false);
        else
            Moved(n) = struct('SG', SG, 'x', branch(end).x, ...
                'parameters', branch(end).parameters, 'E', branch(end).E, ...
                'origin_m', m_k, 'ok', true);
        end
    catch ME
        fprintf('  SG %4d: continuation from m=%.4e to m=%.4e FAILED: %s\n', ...
            SG, m_k, m_target, ME.message);
        Moved(n) = struct('SG', SG, 'x', [], 'parameters', [], 'E', NaN, ...
            'origin_m', m_k, 'ok', false);
    end
end

nFailed = sum(~[Moved.ok]);
if nFailed > 0
    fprintf('\n%d of %d candidate(s) failed to reach m = %.4e and were dropped.\n', ...
        nFailed, Ncand, m_target);
end
Moved = Moved([Moved.ok]);

if isempty(Moved)
    error('No profiles survived the move to m = %.4e.', m_target);
end

%% Keep only the lowest-energy solution per space group at the common target
SGs = [Moved.SG];
unique_SGs = unique(SGs);
BestSols = struct('SG', {}, 'x', {}, 'parameters', {}, 'E', {});

for k = 1:numel(unique_SGs)
    idx = find(SGs == unique_SGs(k));
    [~, best] = min([Moved(idx).E]);
    n = numel(BestSols) + 1;
    BestSols(n).SG         = Moved(idx(best)).SG;
    BestSols(n).x          = Moved(idx(best)).x;
    BestSols(n).parameters = Moved(idx(best)).parameters;
    BestSols(n).E          = Moved(idx(best)).E;
end
[~, ord] = sort([BestSols.SG]);
BestSols = BestSols(ord);

fprintf('\n%d distinct space group(s) retained at m = %.4e:\n', numel(BestSols), m_target);
for k = 1:numel(BestSols)
    fprintf('  SG %4d  E=%+.8e\n', BestSols(k).SG, BestSols(k).E);
end

%% Optional: re-verify at the common target
%  Continuation invalidates any proof done at the origin m, so this repeats
%  the same rigorous check FindMinByType itself would have applied, now at
%  m_target. Dedup is left off here: the lowest-energy-per-SG step above
%  already deduplicated within each SG (cross-SG duplicate structures are
%  ReduceToCanonical's job, not attempted by this driver).
if DoVerifyFinal
    fprintf('\nVerifying combined solutions at m = %.4e...\n', m_target);
    vopts = VerifyOptsFinal;
    vopts.DoDedup = false;
    BestSols = VerifyStartingProfiles(BestSols, vopts);
end

%% Save
RunParams = struct( ...
    'm_values', m_values, 'm_target', m_target, ...
    'mtoalpha_factor', mtoalpha_factor, ...
    'steps_per_decade', steps_per_decade, ...
    'opts', opts, 'sd_opts', sd_opts, ...
    'DoVerifyFinal', DoVerifyFinal, 'VerifyOptsFinal', VerifyOptsFinal, ...
    'Provenance', Provenance);

fname = sprintf('FindMinByTypeMultiM_mtarget%.0e.mat', m_target);
save(fname, 'BestSols', 'Moved', 'AllRuns', 'RunParams');
fprintf('\nSaved to %s\n', fname);

save('RefinedSols.mat', 'BestSols', 'RunParams');
fprintf('Saved BestSols to RefinedSols.mat\n');

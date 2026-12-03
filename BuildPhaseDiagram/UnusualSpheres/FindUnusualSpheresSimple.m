% FindUnusualSpheresSimple.m
% Minimal search for the A15 (SG 223) and sigma (SG 136) Frank-Kasper
% sphere phases. Crystallographic seed -> fixed-domain steepest descent
% -> one variable-domain Newton solve. No parameter grid, no domain-size
% scan, no alternating block descent, no constrained phases. See
% FindUnusualSpheresFromWyckoff.m / FindUnusualSpheresConstrained.m for
% the elaborated versions.
%
% For each space group, at its single LB-derived (m, alpha) target
% (LBTargetForSG.m) and crystallographic cell size (LBCellSizeForSG.m):
%   1. build the structure-factor seed from the Wyckoff positions,
%      rescaled to amplitude sqrt(alpha)
%   2. steepest descent on b with the domain held fixed -- Armijo
%      backtracked, so a raw large-amplitude seed cannot overshoot to
%      b=0 the way the undamped Newton step in computezero would
%   3. ONE computezero call: full Newton, domain free to relax
%   4. report E, residual |F|, |b|
%
% A result with |b| ~ 0 is not a bug: it means this seed does not sit in
% a non-trivial basin at this (m, alpha). The constrained script is the
% deliberate follow-up for that case.

clear;
CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(CodeRoot));
% Anchor to BuildPhaseDiagram/ (not this file's own UnusualSpheres/
% subdirectory) regardless of the caller's pwd -- every pipeline stage
% (AlphaStart.mat, RefinedSols.mat, MBranch_alpha_*.mat, ...) reads/writes
% bare filenames in that one directory, and this script's own output
% (UnusualSpheresSimple_Results.mat) must land there too so
% MergeUnusualSpheresIntoAlphaBranch.m can find it.
cd(fullfile(CodeRoot, 'BuildPhaseDiagram'));

%% Options
SGv       = [223, 136];   % 223 = A15 (Pm-3n, cubic, J=1)
                          % 136 = sigma (P4_2/mnm, tetragonal, J=2)
K_content = 4;            % Fourier truncation. Was 8 -- but the other (typical)
                          % phases run at K0=2/KMax=6 (FindMinSD.m defaults),
                          % ~10-50 reduced modes; K=8 gave A15 568 modes and
                          % sigma 6428 (a day, then 8+ hours and still not
                          % done, for the branch merge). Now that the seed is
                          % Gaussian-smoothed (BumpSigmaScale suppresses the
                          % high-|k| content K=8 was originally sized to
                          % resolve), K=4 is a much better-matched truncation
                          % -- re-verify with ProjExtra that the converged
                          % result is still genuinely non-trivial, not just
                          % under-resolved into a collapse.

% Seed amplitude. [] uses sqrt(alpha) (the natural PFC pattern scale, ~1
% here); a number overrides it. A sharp seed at amplitude ~1 sits far
% outside any basin and descent runs away, so start small.
SeedAmp = 0.2;

% Seed smoothing. Replace the infinitely-sharp delta-function seed with
% Gaussian bumps of the notes' compact-bump radius a0 (LBBumpSigmaForSG),
% scaled by BumpSigmaScale:
%   BumpSigmaScale = 0    -> raw delta seed (no smoothing)
%   BumpSigmaScale = 1    -> a0 read literally as the Gaussian sigma
%   BumpSigmaScale < 1    -> a0 read as a support radius (milder low-pass,
%                             retains more of the multi-atom structure)
% Sweep this: a0 as sigma (=1) suppresses even the primary shell hard --
% confirmed via ProjExtra to collapse A15 onto its BCC core (extra
% amplitude ~1.6% of |b|). Backed off to retain more real structure.
BumpSigmaScale = 0.3;

%% Search
Results = repmat(struct('SG',[],'m',[],'alpha',[],'kappa0',[],'kappa',[], ...
    'seedamp',NaN,'sigma_frac',[], ...
    'E',NaN,'nF',NaN,'bnorm',NaN,'sdflag',NaN,'newtonflag',NaN, ...
    'nontrivial',false,'x',[],'parameters',[],'error',''), 1, numel(SGv));

for i = 1:numel(SGv)
    SG    = SGv(i);
    entry = Results(i);
    entry.SG = SG;

    try
        [m, alpha]  = LBTargetForSG(SG);
        kappa0      = LBCellSizeForSG(SG);
        groupinfo   = symmetrycharacteristics(SG);
        J           = groupinfo.J;
        R           = WyckoffCoordinates(SG);

        entry.m = m;  entry.alpha = alpha;  entry.kappa0 = kappa0;

        fprintf('\n=== SG %d: %d atoms/cell, J=%d,  m=%.4f  alpha=%.4f  kappa0=%s ===\n', ...
            SG, size(R,1), J, m, alpha, mat2str(kappa0(:).', 4));

        % --- parameters ---------------------------------------------------
        parameters = struct();
        parameters.problem = PFCproblemparameters;
        parameters.problem.SG          = SG;
        parameters.problem.mean        = m;
        parameters.problem.alpha       = alpha;
        parameters.problem.fixeddomain = true;
        parameters.problem.kappa       = kappa0;
        parameters.RealGroup           = AllReal(SG);
        parameters.sizing.K   = K_content;
        parameters.sizing.tau = kappa0;
        parameters.sizing.N   = findtensorsize(K_content, kappa0, SG);

        % --- 1. structure-factor seed ----------------------------------
        if isempty(SeedAmp), amp = sqrt(alpha); else, amp = SeedAmp; end
        if BumpSigmaScale > 0
            sigma_frac = BumpSigmaScale * LBBumpSigmaForSG(SG);
        else
            sigma_frac = [];
        end
        entry.seedamp    = amp;
        entry.sigma_frac = sigma_frac;

        [x, seedinfo] = StructureFactorSeed(R, parameters, amp, sigma_frac);
        x.kappa = kappa0;
        fprintf('  seed: amp = %.3g   bump sigma_frac = %s   rawnorm = %.3e\n', ...
            amp, mat2str(sigma_frac, 3), seedinfo.rawnorm);
        if seedinfo.rawnorm == 0
            fprintf('  --> seed projected to exactly zero (R may not match SG symmetry); skipping.\n');
            Results(i) = entry;
            continue;
        end

        % --- 2. fixed-domain steepest descent ------------------------
        [x, E_sd, entry.sdflag] = SteepestDescent(x, parameters);
        fprintf('  fixed-domain SD:  E = %+.6e   |b| = %.3e   (flag %d)\n', ...
            E_sd, norm(x.b), entry.sdflag);

        % --- 3. one variable-domain Newton solve --------------------
        parameters.problem.fixeddomain = false;
        parameters.problem.kappa       = x.kappa;
        [x, parameters, entry.newtonflag] = computezero(x, parameters);

        % --- 4. report ---------------------------------------------
        entry.E     = determineE(x, parameters);
        entry.nF    = norm(determineF(x, parameters));
        entry.bnorm = norm(x.b);
        entry.kappa = x.kappa;
        entry.nontrivial = (entry.bnorm > 1e-6) && (entry.nF < 1e-5);
        entry.x          = x;            % kept so the result can be re-plotted
        entry.parameters = parameters;   % (plotsolution needs c=reducedtofull(x.b,...) + kappa + SG)

        fprintf('  Newton (domain free):  E = %+.8e   |F| = %.2e   |b| = %.3e   kappa = %s   (flag %d)\n', ...
            entry.E, entry.nF, entry.bnorm, mat2str(entry.kappa(:).', 4), entry.newtonflag);
        if entry.bnorm <= 1e-6
            fprintf('  --> collapsed to the trivial (b=0) state at this (m,alpha).\n');
        elseif entry.nontrivial
            fprintf('  --> non-trivial critical point.\n');
        else
            fprintf('  --> non-trivial but |F| still large -- Newton not converged.\n');
        end

    catch ME
        entry.error = ME.message;
        fprintf('  FAILED: %s\n', ME.message);
        for k = 1:numel(ME.stack)
            fprintf('    at %s line %d\n', ME.stack(k).name, ME.stack(k).line);
        end
    end

    Results(i) = entry;
end

%% Summary
fprintf('\n=== Summary ===\n');
for i = 1:numel(Results)
    r = Results(i);
    if ~isempty(r.error)
        fprintf('SG %4d:  ERROR (%s)\n', r.SG, r.error);
    elseif isnan(r.bnorm)
        fprintf('SG %4d:  skipped (zero seed)\n', r.SG);
    elseif r.bnorm <= 1e-6
        fprintf('SG %4d:  trivial (b=0)     E=%+.8e\n', r.SG, r.E);
    else
        tag = 'NOT converged'; if r.nontrivial, tag = 'non-trivial'; end
        fprintf('SG %4d:  %-13s   E=%+.8e   |F|=%.2e   |b|=%.3e\n', ...
            r.SG, tag, r.E, r.nF, r.bnorm);
    end
end

save('UnusualSpheresSimple_Results.mat', 'Results');
fprintf('\nSaved Results to UnusualSpheresSimple_Results.mat\n');

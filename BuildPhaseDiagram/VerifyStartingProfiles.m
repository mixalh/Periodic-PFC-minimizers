function BestSols = VerifyStartingProfiles(BestSols, opts)
%VERIFYSTARTINGPROFILES  Prove, filter, and deduplicate refined starting profiles.
%
%   BESTSOLS = VERIFYSTARTINGPROFILES(BESTSOLS) calls CHECKSOL on every
%   element of BESTSOLS, then:
%     1. Removes solutions with a verified Morse index ~= 0 (saddle points).
%     2. Removes energy duplicates — solutions from different space groups
%        that represent the same physical state (identical proved energy).
%   The returned array contains only distinct, proved local minimisers.
%
%   If the initial proof fails and the memory budget allows, the solution is
%   re-refined with EXTENDEINK (increasing K by Kstep) up to KRetry times.
%
%   INPUT
%     BESTSOLS - struct array from FINDMINBYTYPE / RefinedSols.mat, each with:
%                  .x           solution struct (.b, .kappa)
%                  .parameters  parameter struct (.sizing, .problem, .RealGroup)
%                  .E           energy
%                  .SG          space group number
%
%   OUTPUT
%     BESTSOLS - filtered struct array; each element has extra fields:
%                  .verified    true iff checksol succeeded
%                  .proof       struct with fields:
%                    .success   logical (== .verified)
%                    .flag      checksol exit code:
%                                  0  = proof succeeded
%                                  1  = DF singular (likely trivial solution)
%                                  2  = radii polynomial has no positive root
%                                  3  = r_min > r_star
%                                 -1  = MATLAB exception during proof
%                                 -2  = tensor too large for memory budget
%                                 -3  = kappa has non-negligible imaginary part
%                    .energy    approximate energy at the proved solution
%                    .rsol      error-bound struct (.c, optionally .kappa, .energy)
%                    .index     verified Morse index (NaN if not determinable)
%                    .unique    true if uniqueness in the ball is guaranteed
%                    .K_used    K at which the proof was attempted last
%
%   OPTIONS (all optional, pass as struct)
%     rstar_b     star-radius for b component             [3e-4]
%     rstar_kappa star-radius for kappa component         [3e-4]
%     nu          sequence-space weight-decay rate        [1.1]
%     Kstep       K increment per ExtendinK retry step    [1]
%     KRetry      maximum number of K-extension retries   [3]
%     MemLimit    memory safety limit in bytes            [8*2^30]
%     FilterMorse remove solutions with proved index ~= 0 [true]
%                 (index == NaN means undetermined; these are kept)
%     DoDedup     deduplicate by energy after filtering   [true]
%                 Set false when ReduceToCanonical follows (it deduplicates
%                 better using kappa + energy matching).
%     EnergyTol   relative tolerance for energy equality  [1e-6]
%                 (pairs with |E_i - E_j|/|E_i| < EnergyTol are duplicates)
%     Verbose     print per-solution progress             [true]
%     SaveFile    .mat file to save final BestSols        ['RefinedSols.mat']
%                 (set to '' to suppress saving)
%
%   TYPICAL USAGE
%     load RefinedSols          % loads BestSols from FindMinByType
%     BestSols = VerifyStartingProfiles(BestSols);
%     % BestSols now contains only distinct proved minimisers.
%
%   See also CHECKSOL, FINDMINBYTYPE, REFINESDSOLS, EXTENDEINK.

if nargin < 2 || isempty(opts), opts = struct(); end

rstar_b     = vpopt(opts, 'rstar_b',     3e-4);
rstar_kappa = vpopt(opts, 'rstar_kappa', 3e-4);
nu          = vpopt(opts, 'nu',          1.1);
Kstep       = vpopt(opts, 'Kstep',      1);
KRetry      = vpopt(opts, 'KRetry',     3);
MemLimit    = vpopt(opts, 'MemLimit',   8 * 2^30);
FilterMorse = vpopt(opts, 'FilterMorse', true);
DoDedup     = vpopt(opts, 'DoDedup',    true);
EnergyTol   = vpopt(opts, 'EnergyTol',  1e-6);
Verbose     = vpopt(opts, 'Verbose',    true);
SaveFile    = vpopt(opts, 'SaveFile',   'RefinedSols.mat');

N = numel(BestSols);
if N == 0
    if Verbose, fprintf('VerifyStartingProfiles: empty input.\n'); end
    return;
end

if Verbose
    fprintf('VerifyStartingProfiles: attempting proof for %d solution(s)...\n\n', N);
end

% =========================================================================
%  Proof loop
% =========================================================================
nPass = 0;
nFail = 0;

for i = 1:N
    x          = BestSols(i).x;
    parameters = BestSols(i).parameters;
    SG         = BestSols(i).SG;

    if Verbose
        fprintf('[%d/%d]  SG %4d  E=%+.6e  |b|=%d\n', ...
                i, N, SG, BestSols(i).E, length(x.b));
    end

    % ---- Imaginary kappa guard ------------------------------------------
    % Kappa must be real.  Snap tiny imaginary parts to zero; discard
    % solutions where the imaginary part is non-negligible.
    kapImag = max(abs(imag(x.kappa)));
    if kapImag > 0
        if kapImag < 1e-12
            x.kappa = real(x.kappa);
            BestSols(i).x.kappa = x.kappa;
        else
            if Verbose
                fprintf('  --> SKIPPED   kappa has imaginary part %.2e\n', kapImag);
            end
            pr.success = false;
            pr.flag    = -3;
            pr.energy  = NaN;
            pr.rsol    = struct('c', NaN);
            pr.index   = NaN;
            pr.unique  = false;
            pr.K_used  = parameters.sizing.K;
            BestSols(i).verified = false;
            BestSols(i).proof    = pr;
            nFail = nFail + 1;
            continue;
        end
    end

    % Proof-with-retry (CHECKSOL, retrying via EXTENDEINK up to KRetry
    % times) -- see PROVESOLUTION.M, shared with VERIFYCOEXISTENCECROSSING.M.
    proveOpts = struct('rstar_b', rstar_b, 'rstar_kappa', rstar_kappa, ...
        'nu', nu, 'Kstep', Kstep, 'KRetry', KRetry, 'MemLimit', MemLimit, ...
        'Verbose', Verbose);
    [pr, K_used] = ProveSolution(x, parameters, proveOpts);
    pr.K_used = K_used;

    BestSols(i).verified = pr.success;
    BestSols(i).proof    = pr;

    if pr.success
        nPass = nPass + 1;
        if Verbose
            fprintf('  --> VERIFIED   K=%d  index=%d  rsol.c=%.2e\n', ...
                    K_used, pr.index, pr.rsol.c);
        end
    else
        nFail = nFail + 1;
        if Verbose
            fprintf('  --> FAILED     flag=%d  K=%d\n', pr.flag, K_used);
        end
    end
end

% =========================================================================
%  Summary of raw proof results
% =========================================================================
if Verbose
    fprintf('\n=== Verification complete: %d/%d proved ===\n', nPass, N);
    for i = 1:N
        pr  = BestSols(i).proof;
        tag = '  FAIL';
        if BestSols(i).verified, tag = '  PASS'; end
        fprintf('%s  #%-2d  SG %4d  E=%+.8e  flag=%2d  K=%d\n', ...
                tag, i, BestSols(i).SG, BestSols(i).E, pr.flag, pr.K_used);
    end
end

% =========================================================================
%  Filter 0: Remove all unverified solutions
%  Anything that failed the proof (wrong kappa, singular DF, memory limit,
%  exception, ...) is dropped here so downstream code only sees proved sols.
% =========================================================================
nBefore = numel(BestSols);
BestSols = BestSols([BestSols.verified]);
nDropped = nBefore - numel(BestSols);
if nDropped > 0 && Verbose
    fprintf('\nRemoved %d unverified solution(s).\n', nDropped);
end

% =========================================================================
%  Filter 1: Morse index
%  Remove solutions with a proved index != 0.  Solutions where the index
%  could not be determined (NaN) are kept conservatively.
% =========================================================================
if FilterMorse
    indices = arrayfun(@(s) s.proof.index, BestSols);
    remove  = ~isnan(indices) & (indices ~= 0);
    if any(remove) && Verbose
        fprintf('\nMorse-index filter: removing %d solution(s) with index ~= 0:\n', sum(remove));
        idx = find(remove);
        for k = idx
            fprintf('  SG %4d  E=%+.8e  index=%d\n', ...
                    BestSols(k).SG, BestSols(k).E, BestSols(k).proof.index);
        end
    end
    BestSols = BestSols(~remove);
end

% =========================================================================
%  Filter 2: Energy duplicates (skipped when ReduceToCanonical follows)
%  When two entries have |E_i - E_j| / |E_i| < EnergyTol they represent
%  the same physical state in different (sub-)group settings.
%
%  Among duplicates we keep the most symmetric representative:
%    - positive SG (3D): highest SG number (ITA orders by symmetry within
%      each crystal system, so the largest number is most symmetric)
%    - negative SG (2D): most negative number (e.g. -17 = p6m is the most
%      symmetric 2D wallpaper group)
% =========================================================================
if DoDedup && numel(BestSols) > 1
    Es  = [BestSols.E];
    SGs = [BestSols.SG];
    N2  = numel(BestSols);

    % Cluster indices: cluster(i) = representative index for solution i.
    % Initialise each solution as its own representative.
    rep = 1:N2;
    for i = 1:N2
        for j = i+1:N2
            rel = abs(Es(i) - Es(j)) / max(abs(Es(i)), 1e-30);
            if rel < EnergyTol
                % i and j are duplicates — link j to i's cluster root
                r = rep(i);
                % Choose the more symmetric SG as representative
                if is_more_symmetric(SGs(j), SGs(r))
                    % j's SG is more symmetric: redirect the whole cluster to j
                    old_r = r;
                    for k = 1:N2
                        if rep(k) == old_r, rep(k) = j; end
                    end
                else
                    rep(j) = r;
                end
            end
        end
    end

    % Keep only the cluster representatives (indices where rep(i)==i).
    keep = (rep == (1:N2));
    nDup = N2 - sum(keep);
    if nDup > 0 && Verbose
        fprintf('\nEnergy deduplication (tol=%.0e): removing %d duplicate(s):\n', ...
                EnergyTol, nDup);
        for k = find(~keep)
            fprintf('  SG %4d  E=%+.8e  (kept as SG %4d)\n', ...
                    BestSols(k).SG, BestSols(k).E, BestSols(rep(k)).SG);
        end
    end
    BestSols = BestSols(keep);
end

% =========================================================================
%  Final summary
% =========================================================================
if Verbose
    fprintf('\n=== %d distinct proved minimiser(s) retained ===\n', numel(BestSols));
    for i = 1:numel(BestSols)
        pr = BestSols(i).proof;
        fprintf('  #%-2d  SG %4d  E=%+.8e  index=%d  K=%d\n', ...
                i, BestSols(i).SG, BestSols(i).E, pr.index, pr.K_used);
    end
end

% =========================================================================
%  Save
% =========================================================================
if ~isempty(SaveFile)
    save(SaveFile, 'BestSols');
    if Verbose
        fprintf('\nSaved %d solution(s) to %s\n', numel(BestSols), SaveFile);
    end
end

end % VerifyStartingProfiles


% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================
% (the proof-with-retry logic itself now lives in PROVESOLUTION.M, shared
% with VERIFYCOEXISTENCECROSSING.M)

% -------------------------------------------------------------------------

function v = vpopt(s, field, default)
    if isfield(s, field); v = s.(field); else; v = default; end
end

% -------------------------------------------------------------------------

function result = is_more_symmetric(sgA, sgB)
%IS_MORE_SYMMETRIC  True if sgA is the more symmetric of two space groups.
%   For 3D groups (positive SG): higher number = more symmetric.
%   For 2D groups (negative SG): more negative = more symmetric.
%   Mixed sign: 3D groups are preferred over 2D.
    if sign(sgA) ~= sign(sgB)
        result = sgA > 0;   % prefer 3D over 2D when mixed
    elseif sgA > 0
        result = sgA > sgB; % 3D: higher number wins
    else
        result = sgA < sgB; % 2D: more negative wins
    end
end

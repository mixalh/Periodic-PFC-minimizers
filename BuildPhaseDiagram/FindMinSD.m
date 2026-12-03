function Sols = FindMinSD(alpha, m, SGv, opts, sd_opts)
%FINDMINSD  Find energy-minimising PFC solutions near bifurcation via steepest descent.
%
%   SOLS = FINDMINSD(ALPHA, M) searches for local energy minimisers of the
%   Phase-Field Crystal model at bifurcation parameter ALPHA and mean density M
%   by running STEEPESTDESCENT from multiple random starting points.  All space
%   groups in the default 'important' list are searched.
%
%   The strategy mirrors RUNDIRECTMIN but replaces the global search with
%   many cheap gradient-descent runs from small (K=3..5) Fourier truncations.
%   This is particularly effective near the first bifurcation because:
%     (a) Only a few Fourier modes are active.
%     (b) Gradient flow naturally amplifies the unstable (Lambda < 0) modes.
%     (c) Steepest descent is cheaper per restart than a full global search.
%
%   INPUTS
%     alpha   - bifurcation parameter, e.g. 1e-3
%     m       - mean density.  A good choice near bifurcation is
%               m = sqrt(2*alpha)/3 / 2  (half the critical mean).
%     SGv     - vector of space group numbers to search.
%               Default:  [-17;-11;-8;0;70;88;128;166;191;194;221;225;227;228;229;230]
%               minus the trivial groups [-2;-1;1..17].
%     opts    - driver options struct (all fields optional):
%                 NumRestarts  random restarts per (SG, kappa) pair  [10]
%                 KFindKappa   K used (with tau=ones) for FindKappa   [10]
%                              Must be large enough that FindKappa
%                              can see all candidate mode triples and
%                              verify the separation condition.
%                 MaxKappaCandidates  cap on distinct kappa candidates
%                              FindKappa returns per SG, keeping the
%                              best-separated ones first               [12]
%                 K0           starting K for descent (kappa-metric)  [3]
%                              With tau=kappa the critical modes are
%                              at |k|_kappa=1 and 3rd harmonics at 3,
%                              so K0=3 is generally sufficient.
%                 KMax         ceiling K if K0 gives too few modes    [6]
%                 ETol         discard solutions with E > ETol       [1e-4]
%                 NormMin      discard if ||b|| < NormMin*sqrt(alpha) [0.05]
%                              Rejects tiny-amplitude junk: the true
%                              nontrivial minimum has |b| ~ sqrt(alpha)
%                              so 5% of that is a safe lower bound.
%                 CritFracMin  discard if ||b(CritInds)||/||b|| < this [0.5]
%                              After descent the J starting modes must
%                              carry at least this fraction of the total
%                              norm; if not, SD wandered to a solution
%                              whose dominant modes are not the critical
%                              ones for this SG/kappa (wrong crystal).
%                              Also, skip any kappa where fewer than J
%                              critical modes were found in the ball.
%                 DoDupCheck   remove duplicate energies within SG   [true]
%                 Verbose      print search progress                 [true]
%     sd_opts - options passed directly to STEEPESTDESCENT (optional).
%               Useful fields: MaxIter, TolGrad, Verbose.
%
%   OUTPUT
%     SOLS  - struct array sorted by ascending energy, each element:
%               .x          solution struct (.b, .kappa)
%               .parameters parameters struct at solution
%               .E          energy
%               .SG         space group number
%               .nF         ||F(x)||  (Euler-Lagrange residual)
%               .flag       SteepestDescent exit flag (0 = converged)
%
%   EXAMPLE
%     alpha = 1e-3;
%     m = sqrt(2*alpha)/3 * 0.5;
%     Sols = FindMinSD(alpha, m);
%     % refine the best solution to machine precision with Newton:
%     x = Sols(1).x;  par = Sols(1).parameters;
%     [xN, parN, flag] = computezeroNUMERIC(x, par);  % fixed-domain Newton
%     % then relax the domain:
%     parN.problem.fixeddomain = false;
%     [xN, parN, flag] = computezeroNUMERIC(xN, parN);
%
%   See also STEEPESTDESCENT, RUNDIRECTMIN, FINDKAPPA, COMPUTEZERONUMERIC.

% =========================================================================
%  Defaults
% =========================================================================
if nargin < 3 || isempty(SGv)
    % Groups most likely to yield global minimisers (from numerical experience).
    SGv = [-17; -11; -8; 0; 70; 88; 128; 166; 191; 194; 221; 225; 227; 228; 229; 230];
    skiplist = [-2; -1; (1:17)'];
    SGv = setdiff(SGv, skiplist);
end
if nargin < 4 || isempty(opts),    opts    = struct(); end
if nargin < 5 || isempty(sd_opts), sd_opts = struct(); end

NumRestarts  = sdopt(opts, 'NumRestarts',  10);
KFindKappa   = sdopt(opts, 'KFindKappa',   10);  % K used with tau=ones to find kappa
MaxKappaCandidates = sdopt(opts, 'MaxKappaCandidates', 12);  % cap on FindKappa's candidates per SG
K0           = sdopt(opts, 'K0',            2);  % starting K for descent (kappa-metric)
KMax         = sdopt(opts, 'KMax',          6);  % ceiling if K0 gives too few modes
ETol         = sdopt(opts, 'ETol',        1e-4);
NormMin      = sdopt(opts, 'NormMin',     0.05);
CritFracMin  = sdopt(opts, 'CritFracMin', 0.5);
DoDupCheck   = sdopt(opts, 'DoDupCheck',  true);
Verbose      = sdopt(opts, 'Verbose',     true);

% Suppress inner SD output unless user explicitly requests it.
if ~isfield(sd_opts, 'Verbose'), sd_opts.Verbose = false; end

% =========================================================================
%  Main search loop  (parallel over space groups)
% =========================================================================
if Verbose
    fprintf('FindMinSD:  alpha = %.4e   m = %.4e\n', alpha, m);
    fprintf('Restarts/kappa = %d   KFindKappa = %d   K0 = %d   KMax = %d\n', ...
            NumRestarts, KFindKappa, K0, KMax);
    fprintf('Searching %d space group(s).\n\n', length(SGv));
end

% Each parfor iteration writes its solutions into one cell; aggregated after.
SGSols = cell(length(SGv), 1);

parfor iSG = 1:length(SGv)
    SG         = SGv(iSG);
    localSols  = [];
    nLocalSols = 0;
    parameters = struct();   % must be assigned before sub-fields for parfor classifier

    if Verbose
        fprintf('--- SG %4d  (%d/%d) ---\n', SG, iSG, length(SGv));
    end

    % ---- Build base parameter structure for this SG --------------------
    groupinfo                      = symmetrycharacteristics(SG);
    J                              = groupinfo.J;
    parameters.problem             = PFCproblemparameters;
    parameters.problem.fixeddomain = true;   % fixed domain for initial search
    parameters.problem.SG          = SG;
    parameters.problem.mean        = m;
    parameters.problem.alpha       = alpha;
    parameters.RealGroup           = AllReal(SG);
    parameters.sizing.tau          = ones(J, 1);

    % ---- Find candidate kappa values -----------------------------------
    % Use a large ball (KFindKappa, tau=ones) so FindKappa sees enough
    % candidate mode triples and can verify the separation condition
    % min(ff) > 1 reliably.  The descent will later use a much smaller
    % ball (K0, tau=kappa) once kappa is known.
    parameters.sizing.K = KFindKappa;
    parameters.sizing.N = findtensorsize(KFindKappa, parameters.sizing.tau, SG);

    % Use a flag rather than continue so SGSols{iSG} is always assigned.
    Kappa     = [];   % pre-init so parfor classifier sees assignment before use
    KappaInfo = [];
    kappaOK   = true;
    try
        % Capture the 4th output: struct array where KappaInfo(i).M holds
        % the J critical wave vectors (integer coords) for the i-th kappa.
        [Kappa, ~, ~, KappaInfo] = FindKappa(parameters, MaxKappaCandidates);
    catch ME
        kappaOK = false;
        if Verbose
            fprintf('  FindKappa failed (%s).  Skipping.\n', ME.message);
        end
    end

    if kappaOK

        [~, NKappa] = size(Kappa);
        if Verbose
            fprintf('  %d kappa candidate(s).\n', NKappa);
        end

        % ---- Loop over kappa candidates --------------------------------
        for iK = 1:NKappa
            kappa = Kappa(:, iK);

            % Critical wave vectors for this candidate (J x 3, integer coords).
            % Captured once here from the FIRST FindKappa call (tau=ones).
            % We do NOT call FindKappa again with tau=kappa because the
            % separability condition min(ff) > 1 can fail when changing tau
            % brings new modes onto the critical shell — producing the Inds=1
            % fallback that misreports the critical-mode count.
            wvecs = KappaInfo(iK).M;   % J x 3

            % ---- Find smallest K (kappa-metric) with enough reduced modes
            % With tau=kappa the critical modes sit at |k|_kappa = 1, so K=K0
            % is already rich enough for 3rd harmonics.  We just need at least
            % J+1 modes so the domain equations are non-degenerate; increment
            % K only if that minimum is not met (rare in practice).
            Kcurr = K0;
            lb    = 0;
            while lb < J + 1 && Kcurr <= KMax
                parameters.sizing.K   = Kcurr;
                parameters.sizing.tau = kappa;
                N = findtensorsize(Kcurr, kappa, SG);
                parameters.sizing.N   = N;
                b_test = fulltoreduced(zeros(2*N+1), parameters.sizing, parameters.problem);
                lb     = length(b_test);
                if lb < J + 1
                    Kcurr = Kcurr + 1;
                end
            end

            if lb < J + 1
                if Verbose
                    fprintf('  kappa=[%s]: too few modes at K=%d.  Skipping.\n', ...
                            sprintf('%.3f ', kappa'), KMax);
                end
                continue;
            end

            % Freeze parameters at this (SG, kappa, K).
            parameters.problem.kappa  = kappa;
            parameters.sizing.K       = Kcurr;
            parameters.sizing.tau     = kappa;
            N = findtensorsize(Kcurr, kappa, SG);
            parameters.sizing.N       = N;

            % Amplitude scale near bifurcation.
            % The nontrivial minimum has |b*| ~ sqrt(alpha/C) where C ~ 1-3
            % from the cubic coupling.  Starting at sqrt(alpha) places the
            % initial guess within a factor of sqrt(C) of the minimum, which
            % steepest descent reaches in a few hundred steps.
            % (The old formula sqrt(alpha)*m was ~100x too small, causing SD
            %  to stall far from the solution and return near-trivial starting
            %  points that Newton then collapses to b=0.)
            amp = sqrt(alpha);

            % ---- Find critical mode indices by wave-vector matching ------
            % wvecs rows are integer (kx,ky,kz) coordinates of the J critical
            % modes.  Locate them in the current kredball (tau=kappa) by exact
            % integer comparison — robust to tau changing the ball shape.
            [kxc, kyc, kzc, ~, ~, ~, kredball_c] = counters(parameters.sizing, parameters.problem);
            Mk_c  = [kxc(kredball_c) kyc(kredball_c) kzc(kredball_c)];
            M_red = size(Mk_c, 1);

            CritInds = zeros(size(wvecs, 1), 1);
            nFound   = 0;
            for jj = 1:size(wvecs, 1)
                wv  = wvecs(jj, :);
                idx = find(Mk_c(:,1)==wv(1) & Mk_c(:,2)==wv(2) & Mk_c(:,3)==wv(3), 1);
                if ~isempty(idx)
                    nFound = nFound + 1;
                    CritInds(nFound) = idx;
                end
            end
            CritInds = CritInds(1:nFound);

            if Verbose
                fprintf('  kappa=[%s]  K=%d  M=%d modes  %d/%d critical mode(s)\n', ...
                        sprintf('%.3f ', kappa'), Kcurr, M_red, nFound, J);
            end

            % If fewer than J critical modes are visible in the ball at
            % this kappa, the kappa does not produce the expected crystal
            % structure for this SG — skip it entirely.
            if nFound < J
                if Verbose
                    fprintf('    Only %d/%d critical modes in ball.  Skipping.\n', nFound, J);
                end
                continue;
            end

            nAccepted = 0;

            % ---- Multiple random restarts -------------------------------
            for iRestart = 1:NumRestarts
                % Initial guess: small noise with critical-mode boost
                b0    = make_init_guess(M_red, CritInds, amp, parameters);
                x0    = struct();   % whole-variable assignment required by parfor
                x0.b     = b0;
                x0.kappa = kappa;

                try
                    [xSD, ESD, flagSD] = SteepestDescent(x0, parameters, sd_opts);
                catch
                    continue;
                end

                % ---- Quality filters ------------------------------------
                % Discard zero solution, positive energy, or non-finite energy.
                if ~isfinite(ESD),                     continue; end
                if ESD > ETol,                          continue; end
                if norm(xSD.b) < NormMin * sqrt(alpha), continue; end

                % ---- Dominant-mode check --------------------------------
                % The J critical modes we seeded must remain the dominant
                % modes in the final solution.  If other modes carry most
                % of the amplitude the SD wandered to a different crystal
                % (this kappa is not the minimiser for this SG).
                critFrac = norm(xSD.b(CritInds)) / max(norm(xSD.b), 1e-14);
                if critFrac < CritFracMin,             continue; end

                nAccepted  = nAccepted + 1;
                nLocalSols = nLocalSols + 1;

                Fs = determineF(xSD, parameters);
                localSols(nLocalSols).x          = xSD;        %#ok<AGROW>
                localSols(nLocalSols).parameters = parameters; %#ok<AGROW>
                localSols(nLocalSols).E          = ESD;        %#ok<AGROW>
                localSols(nLocalSols).SG         = SG;         %#ok<AGROW>
                localSols(nLocalSols).flag       = flagSD;      %#ok<AGROW>
                localSols(nLocalSols).nF         = norm(Fs);   %#ok<AGROW>
            end % restarts

            if Verbose
                fprintf('    %d/%d restarts gave E < %.1e\n', ...
                        nAccepted, NumRestarts, ETol);
            end

        end % kappa candidates

        % Per-SG duplicate removal inside parfor (verbose suppressed to
        % avoid interleaving; global summary printed after aggregation).
        if DoDupCheck && ~isempty(localSols)
            localSols = remove_duplicates(localSols, false);
        end

    end % kappaOK

    SGSols{iSG} = localSols;

end % space groups (parfor)

% =========================================================================
%  Post-processing
% =========================================================================

% Aggregate results from all space groups.
nonempty = ~cellfun(@isempty, SGSols);
if ~any(nonempty)
    Sols = [];
    if Verbose, fprintf('\nNo minimisers found.\n'); end
    return;
end
Sols = [SGSols{nonempty}];

% Sort by ascending energy.
[~, idx] = sort([Sols.E]);
Sols = Sols(idx);

if Verbose
    fprintf('\n=== %d unique minimiser(s) ===\n', length(Sols));
    for i = 1:length(Sols)
        fprintf('  #%2d  SG=%4d  E=%+.6e  |F|=%.2e  |b|=%.4e  flag=%d\n', ...
                i, Sols(i).SG, Sols(i).E, Sols(i).nF, ...
                norm(Sols(i).x.b), Sols(i).flag);
    end
end

end % FindMinSD

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function b0 = make_init_guess(M_red, CritInds, amp, parameters)
%MAKE_INIT_GUESS  Random initial guess supported only on the critical modes.
%   Near bifurcation only the J critical modes (Lambda_k ≈ 0) are unstable.
%   All other modes in the ball have Lambda_k > 0 and are driven back to zero
%   by gradient flow regardless of where they start.  Seeding them with noise
%   wastes descent iterations before the actual instability can grow.
%
%   Strategy: b = 0 everywhere, then perturb only CritInds.
%   The harmonic modes (|k|_tau ≈ 2, 3, ...) are populated naturally
%   as the critical-mode amplitude grows through the cubic nonlinearity.

    b0 = zeros(M_red, 1);

    if ~isempty(CritInds)
        b0(CritInds) = amp * (rand(length(CritInds), 1) - 0.5);
    else
        % Fallback if FindKappa failed: tiny noise on all modes.
        b0 = amp * 0.01 * (rand(M_red, 1) - 0.5);
    end

    % For groups with complex coefficients add imaginary noise on CritInds
    % only, then re-symmetrize to respect the space-group structure.
    if parameters.RealGroup ~= 0
        if ~isempty(CritInds)
            b0(CritInds) = b0(CritInds) + 1i * amp * (rand(length(CritInds), 1) - 0.5);
        end
        c  = reducedtofull(b0, parameters.sizing, parameters.problem);
        b0 = fulltoreduced(c,  parameters.sizing, parameters.problem);
    end
end

function Sols = remove_duplicates(Sols, Verbose)
%REMOVE_DUPLICATES  Discard solutions with nearly identical energies in same SG.
%   Two solutions are considered duplicates when their energies agree to
%   within a relative tolerance of 1e-4 (likely rotations/translations of
%   each other).  The higher-energy copy is discarded.

    if nargin < 2, Verbose = false; end
    if isempty(Sols), return; end

    keep = true(1, numel(Sols));
    Es   = [Sols.E];
    SGs  = [Sols.SG];

    for i = 1:numel(Sols)
        if ~keep(i), continue; end
        for j = i+1:numel(Sols)
            if ~keep(j), continue; end
            if SGs(i) ~= SGs(j), continue; end
            rel_diff = abs(Es(i) - Es(j)) / max(abs(Es(i)), 1e-12);
            if rel_diff < 1e-4
                if Es(i) <= Es(j)
                    keep(j) = false;
                else
                    keep(i) = false;
                    break;   % i is gone; no need to compare further
                end
            end
        end
    end

    nRemoved = sum(~keep);
    Sols = Sols(keep);
    if Verbose && nRemoved > 0
        fprintf('  Removed %d duplicate solution(s).\n', nRemoved);
    end
end

function v = sdopt(s, field, default)
    if isfield(s, field); v = s.(field); else; v = default; end
end

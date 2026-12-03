function [pr, K_used] = ProveSolution(x, parameters, opts)
%PROVESOLUTION  Attempt a rigorous existence/(local-)uniqueness proof of
%   one already-converged solution via CHECKSOL, retrying with
%   EXTENDEINK (increasing K by Kstep) up to KRetry times if the initial
%   attempt fails -- factored out of VERIFYSTARTINGPROFILES.M's own
%   ATTEMPT_PROOF/PACK_RESULT/IS_TOO_LARGE local functions so the exact
%   same retry convention can be reused anywhere a single solution needs
%   proving, not just the starting-profile pipeline (e.g.
%   VERIFYCOEXISTENCECROSSING.M's post-hoc checks on either side of a
%   traced equi-energy curve).
%
%   ASSUMES kappa is already real (caller's responsibility -- see
%   VERIFYSTARTINGPROFILES.M's own "imaginary kappa guard" block, run
%   BEFORE it ever calls this, for the established convention: snap a
%   negligible imaginary part to zero, or refuse to call this at all if it
%   is not negligible).
%
%   [PR, K_USED] = PROVESOLUTION(X, PARAMETERS, OPTS)
%     X          - solution struct (.b, .kappa), REAL kappa
%     PARAMETERS - parameter struct (.sizing, .problem, .RealGroup)
%     OPTS       - (optional) struct, fields (defaults shown):
%                    rstar_b     [3e-4]
%                    rstar_kappa [3e-4]
%                    nu          [1.1]
%                    Kstep       [1]
%                    KRetry      [3]
%                    MemLimit    [8*2^30]
%                    Verbose     [false]
%                    UseIntval   [false]  true: pass c to CHECKSOL as an
%                                INTLAB intval, so every bound is computed
%                                in interval arithmetic (rigorous). false:
%                                floating-point bounds (NOT rigorous).
%
%   OUTPUT
%     PR.success  logical (== PR.flag==0)
%     PR.flag     CHECKSOL exit code (see its own header):
%                   0 success, 1 DF singular, 2 no positive rmin,
%                   3 rmin>rstar, -1 MATLAB exception,
%                  -2 tensor too large for MemLimit, -3 (not set here --
%                     see caller's own imaginary-kappa guard instead)
%     PR.energy   approximate energy at the proved solution
%     PR.rsol     error-bound struct (.c, .kappa, .energy)
%     PR.index    verified Morse index (NaN if undeterminable)
%     PR.unique   true if uniqueness in the ball is guaranteed
%     PR.K_used   same as K_USED below, duplicated into PR for convenience
%     PR.KCapped  true if every retry up to KRetry was used without the
%                 CURRENT attempt's K ever exceeding Kmin by much headroom
%                 -- i.e. the retry budget was exhausted rather than the
%                 proof converging comfortably. A caller-side "too many
%                 modes required" signal: true whenever K_USED reached
%                 the initial K + Kstep*KRetry ceiling, whether or not
%                 that final attempt happened to succeed.
%     K_USED      the sizing.K actually used on the last attempt made.
%
%   See also CHECKSOL, EXTENDEINK, VERIFYSTARTINGPROFILES.

if nargin < 3 || isempty(opts), opts = struct(); end

rstar_b     = vpopt(opts, 'rstar_b',     3e-4);
rstar_kappa = vpopt(opts, 'rstar_kappa', 3e-4);
nu          = vpopt(opts, 'nu',          1.1);
Kstep       = vpopt(opts, 'Kstep',      1);
KRetry      = vpopt(opts, 'KRetry',     3);
MemLimit    = vpopt(opts, 'MemLimit',   8 * 2^30);
Verbose     = vpopt(opts, 'Verbose',    false);
UseIntval   = vpopt(opts, 'UseIntval',  false);
MorseSkip   = vpopt(opts, 'MorseSkip',  false);   % defer the Morse index (CHECKSOL)
MorseDump   = vpopt(opts, 'MorseDump',  '');      % with MorseSkip: save its matrix to <MorseDump>_SG<SG>.mat
if UseIntval && ~exist('intval', 'file')
    error('ProveSolution:noINTLAB', 'UseIntval = true but INTLAB is not on the path (run startintlab).');
end

K_initial = parameters.sizing.K;
K_ceiling = K_initial + Kstep * KRetry;

pr.success = false;
pr.flag    = -1;
pr.energy  = NaN;
pr.rsol    = struct('c', NaN);
pr.index   = NaN;
pr.unique  = false;

K_used = K_initial;

if is_too_large(x, parameters.sizing.N, MemLimit)
    pr.flag = -2;
    pr.K_used = K_used;
    pr.KCapped = false;
    return;
end

parameters.proof.rstar.b     = rstar_b;
parameters.proof.rstar.kappa = rstar_kappa;
parameters.proof.K           = parameters.sizing.K;
parameters.proof.nu          = nu;
parameters.numerics          = parameters.sizing;
parameters.proof.morse       = local_morse_opts(MorseSkip, MorseDump, parameters);

y.c     = reducedtofull(x.b, parameters.sizing, parameters.problem);
y.kappa = x.kappa;
if UseIntval
    y.c = intval(y.c);   % CHECKSOL switches to interval arithmetic iff c is intval
end

try
    [success, rsol, energy, index, unique, ~, flag] = checksol(y, parameters);
    pr = pack_result(success, flag, energy, rsol, index, unique);
    if success || flag == 1
        pr.K_used  = K_used;
        pr.KCapped = false;
        return;
    end
catch ME
    if Verbose, fprintf('    checksol exception: %s\n', ME.message); end
    pr.flag = -1;
end

% ---- Retry loop with ExtendinK ---------------------------------------
Sol.x          = x;
Sol.parameters = parameters;

for iTry = 1:KRetry
    try
        Sol = ExtendinK(Sol, Kstep);
    catch ME
        if Verbose, fprintf('    ExtendinK failed (retry %d): %s\n', iTry, ME.message); end
        break;
    end

    x_ext   = Sol.x;
    par_ext = Sol.parameters;
    K_used  = par_ext.sizing.K;

    if is_too_large(x_ext, par_ext.sizing.N, MemLimit)
        pr.flag = -2;
        break;
    end

    par_ext.proof.rstar.b     = rstar_b;
    par_ext.proof.rstar.kappa = rstar_kappa;
    par_ext.proof.K           = par_ext.sizing.K;
    par_ext.proof.nu          = nu;
    par_ext.numerics          = par_ext.sizing;
    par_ext.proof.morse       = local_morse_opts(MorseSkip, MorseDump, par_ext);

    y_ext.c     = reducedtofull(x_ext.b, par_ext.sizing, par_ext.problem);
    y_ext.kappa = x_ext.kappa;
    if UseIntval
        y_ext.c = intval(y_ext.c);
    end

    try
        [success, rsol, energy, index, unique, ~, flag] = checksol(y_ext, par_ext);
        pr = pack_result(success, flag, energy, rsol, index, unique);
        if success || flag == 1
            pr.K_used  = K_used;
            pr.KCapped = (K_used >= K_ceiling);
            return;
        end
    catch ME
        if Verbose, fprintf('    checksol exception (retry %d): %s\n', iTry, ME.message); end
    end
end

pr.K_used  = K_used;
pr.KCapped = (K_used >= K_ceiling);

end

%% ========================================================================
function pr = pack_result(success, flag, energy, rsol, index, unique)
    pr.success = success;
    pr.flag    = flag;
    pr.energy  = energy;
    pr.index   = index;
    pr.unique  = unique;
    if isstruct(rsol)
        pr.rsol = rsol;
    else
        pr.rsol = struct('c', NaN);
    end
end

%% ========================================================================
function too_big = is_too_large(x, N, MemLimit)
    tensor_bytes = max(prod(5 * N), prod(N)^2) * 8;
    too_big = (tensor_bytes > MemLimit) || (length(x.b) > 8000);
end

%% ========================================================================
function v = vpopt(s, field, default)
    if isfield(s, field) && ~isempty(s.(field)); v = s.(field); else; v = default; end
end

function mo = local_morse_opts(MorseSkip, MorseDump, parameters)
% parameters.proof.morse for CHECKSOL: keep any existing fields (e.g. .N),
% add .skip and, with a dump base name, .dump = <MorseDump>_SG<SG>.mat
mo = struct();
if isfield(parameters, 'proof') && isfield(parameters.proof, 'morse')
    mo = parameters.proof.morse;
end
mo.skip = MorseSkip;
mo.dump = '';
if MorseSkip && ~isempty(MorseDump)
    mo.dump = sprintf('%s_SG%d.mat', MorseDump, parameters.problem.SG);
end
end

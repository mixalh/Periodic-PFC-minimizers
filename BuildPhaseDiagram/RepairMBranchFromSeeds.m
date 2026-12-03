function Report = RepairMBranchFromSeeds(SG, Seeds, Opts)
%REPAIRMBRANCHFROMSEEDS  Fill a gap in one SG's m-sweeps, IN PLACE, by
%   re-running the sweep from a seed on the right sheet.
%
%   WHY: at some alphas the sweep started from the AlphaStart checkpoint is
%   on a sheet that folds back early, so the sheet that actually matters
%   for the phase diagram is never reached. Seen for SG136 at
%   alpha 0.6698-0.6987 (11 slices): from m=0.3878 the walk folds back at
%   m~0.43 and halts with code 1 both ways, while the sigma sheet running
%   out to m~0.59 exists on both sides of the gap. With that sheet missing,
%   225/223 won by default there.
%
%   Seeds come from a neighbouring good slice, Newton-continued in alpha
%   at fixed m (see the example below); each is checked to converge before
%   it is used here.
%
%   For every seed: re-run EXTENDINM from it with the same settings as
%   BUILDMBRANCHESBYALPHA_PSAC.M (on the file's own m-grid), then MERGE
%   into that file's MBranch(j) for SG:
%     E        = pointwise min(old E, new E)   (min over sheets -- the same
%                semantics EXTENDINM's envelope already has)
%     branch / PlotData path = old path followed by the new path
%     haltflag = [old; new] rows
%     kappa_rejected: new sweep's rejected points appended (field 'repair')
%   With OPTS.Mode = 'replace', the SG's entry is instead REPLACED by the
%   new sweep (E, branch, PlotData, haltflag, kappa_rejected, fold_cut) --
%   for re-running an entry from scratch with the current EXTENDINM; it is
%   not written if the new sweep covers < MinCoverageFrac of the old valid
%   grid points.
%   SEEDS may carry a per-seed field SG (then the SG argument may be []),
%   and OPTS.Refine = true applies BUILDMBRANCHESBYALPHA_PSAC.M's own
%   Refine/ExtendinK step to each seed first (use for AlphaStart
%   checkpoints, which are stored at K=2).
%   RunParams.Repairs gets one entry per repair. Written via temp file +
%   read-back + rename. The file is left untouched unless the new sweep
%   adds valid grid points or lowers E somewhere.
%
%   SG     space group to repair.
%   SEEDS  struct array: alpha, x, parameters (converged solution at that
%          alpha), and optionally SourceAlpha/SeedM for the record.
%   OPTS   .Dir ('.'), .DryRun (false), and the sweep settings
%          (defaults = BuildMBranchesByAlpha_PSAC.m): turns ([3 1]),
%          TurnsOverrideSGs ([223 136 225]), TurnsOverrideTurns ([8 4]),
%          maxDM_divisor (500), HaltOverrideSGs (136),
%          HaltOverrideMismatchTol (12), HaltOverrideMinDsScale (0.01),
%          HaltOverrideBranchSwitchRetryMax (8), kappa_tol (0.2),
%          UseParallel (true).
%
%   EXAMPLE (the SG136 gap):
%     G = load('MBranch_alpha_0.66612640.mat'); j = find([G.MBranch.SG]==136);
%     br = G.MBranch(j).branch; c = find(abs([br.m]-0.53) < 3e-3);
%     [~,i] = min([br(c).E]); x = br(c(i)).x; par = br(c(i)).parameters;
%     par.problem.mean = 0.53;
%     for a = gap_alphas            % in increasing order
%         par.problem.alpha = a; [x, par] = computezero(x, par);
%         Seeds(end+1) = struct('alpha', a, 'x', x, 'parameters', par, ...
%                               'SourceAlpha', 0.66612640, 'SeedM', 0.53);
%     end
%     Report = RepairMBranchFromSeeds(136, Seeds);
%
%   See also EXTENDINM, BUILDMBRANCHESBYALPHA_PSAC, APPLYKAPPAMASKTOMBRANCHFILES.

if nargin < 3, Opts = struct(); end
Dir       = getopt(Opts, 'Dir', '.');
DryRun    = getopt(Opts, 'DryRun', false);
turns0    = getopt(Opts, 'turns', [3 1]);
TOSGs     = getopt(Opts, 'TurnsOverrideSGs', [223 136 225]);
TOTurns   = getopt(Opts, 'TurnsOverrideTurns', [8 4]);
maxDMdiv  = getopt(Opts, 'maxDM_divisor', 500);
HOSGs     = getopt(Opts, 'HaltOverrideSGs', 136);
HOMis     = getopt(Opts, 'HaltOverrideMismatchTol', 12);
HOMinDs   = getopt(Opts, 'HaltOverrideMinDsScale', 0.01);
HORetry   = getopt(Opts, 'HaltOverrideBranchSwitchRetryMax', 8);
kappa_tol = getopt(Opts, 'kappa_tol', 0.2);
UsePar    = getopt(Opts, 'UseParallel', true);
Mode      = getopt(Opts, 'Mode', 'merge');
DoRefine  = getopt(Opts, 'Refine', false);
MinCov    = getopt(Opts, 'MinCoverageFrac', 0.5);

n = numel(Seeds);
SGs = zeros(1, n); TurnsC = cell(1, n); HaltC = cell(1, n);
for i = 1:n
    if isfield(Seeds, 'SG') && ~isempty(Seeds(i).SG), SGs(i) = Seeds(i).SG; else, SGs(i) = SG; end
    if any(SGs(i) == TOSGs), TurnsC{i} = TOTurns; else, TurnsC{i} = turns0; end
    if any(SGs(i) == HOSGs), HaltC{i} = {HOMis, HOMinDs, HORetry}; else, HaltC{i} = {[], [], []}; end
end
files = arrayfun(@(s) fullfile(Dir, sprintf('MBranch_alpha_%.8f.mat', s.alpha)), Seeds, 'UniformOutput', false);
for i = 1:n
    if ~isfile(files{i})
        error('RepairMBranchFromSeeds:noFile', '%s not found.', files{i});
    end
end

% m-grid per file (the sweep must land on the file's own grid)
mvecs = cell(1, n);
for i = 1:n
    S = load(files{i}, 'MBranch');
    j = find([S.MBranch.SG] == SGs(i), 1);
    if isempty(j) || isempty(S.MBranch(j).m)
        error('RepairMBranchFromSeeds:noSG', 'SG %d has no m-grid in %s.', SGs(i), files{i});
    end
    mvecs{i} = S.MBranch(j).m;
end

% the sweeps (the slow part)
Out = cell(1, n); Enew = cell(1, n); HF = cell(1, n);
if UsePar
    parfor i = 1:n
        [Out{i}, Enew{i}, HF{i}] = run_one(Seeds(i), mvecs{i}, TurnsC{i}, maxDMdiv, HaltC{i}, kappa_tol, DoRefine);
    end
else
    for i = 1:n
        [Out{i}, Enew{i}, HF{i}] = run_one(Seeds(i), mvecs{i}, TurnsC{i}, maxDMdiv, HaltC{i}, kappa_tol, DoRefine);
    end
end

Report = struct('file', files, 'alpha', num2cell([Seeds.alpha]), 'SG', num2cell(SGs), 'haltflag', HF, ...
    'validBefore', NaN, 'validAfter', NaN, 'gridLowered', NaN, 'maxEDrop', NaN, 'written', false);

for i = 1:n
    S = load(files{i});
    MB = S.MBranch; PD = S.PlotData; RunParams = S.RunParams;
    j = find([MB.SG] == SGs(i), 1);
    Eold = MB(j).E(:); En = Enew{i}(:);
    if strcmp(Mode, 'replace')
        Emerged = En;
    else
        Emerged = min(Eold, En);      % min() ignores NaN: either source fills a gap
    end
    lowered = ~isnan(En) & (isnan(Eold) | En < Eold - 1e-14);
    Report(i).validBefore = sum(~isnan(Eold));
    Report(i).validAfter = sum(~isnan(Emerged));
    Report(i).gridLowered = sum(lowered);
    Report(i).maxEDrop = max([0; Eold(lowered & ~isnan(Eold)) - En(lowered & ~isnan(Eold))]);
    O = Out{i};
    if ~isfield(MB, 'kappa_rejected'), [MB.kappa_rejected] = deal([]); end
    if ~isfield(MB, 'fold_cut'), [MB.fold_cut] = deal([]); end
    if strcmp(Mode, 'replace')
        if DryRun || Report(i).validAfter < MinCov * Report(i).validBefore
            continue;
        end
        MB(j).E = En;
        MB(j).branch = O.AllSols;
        PD(j).Allm = O.Allm;
        PD(j).AllE = O.AllE;
        MB(j).haltflag = HF{i};
        MB(j).kappa_rejected = O.KappaRejected;
        MB(j).fold_cut = O.FoldCut;
    else
        if DryRun || ~any(lowered)
            continue;
        end
        MB(j).E = Emerged;
        MB(j).branch = [MB(j).branch(:)', O.AllSols(:)'];
        PD(j).Allm = [PD(j).Allm(:)', O.Allm(:)'];
        PD(j).AllE = [PD(j).AllE(:)', O.AllE(:)'];
        MB(j).haltflag = [MB(j).haltflag; HF{i}];
        kr = MB(j).kappa_rejected;
        if isempty(kr) || ~isstruct(kr), kr = struct(); end
        kr.repair = O.KappaRejected;
        MB(j).kappa_rejected = kr;
    end
    rep = struct('SG', SGs(i), 'Mode', Mode, 'when', datestr(now, 'yyyy-mm-dd HH:MM:SS'), ... %#ok<TNOW1,DATST>
        'how', 'RepairMBranchFromSeeds: re-swept from a neighbour-continued seed, merged by pointwise min', ...
        'SeedM', Seeds(i).parameters.problem.mean, 'SourceAlpha', getfield_or(Seeds(i), 'SourceAlpha', NaN), ...
        'haltflag', HF{i}, 'validBefore', Report(i).validBefore, 'validAfter', Report(i).validAfter, ...
        'gridLowered', Report(i).gridLowered, 'Provenance', get_run_provenance());
    if isfield(RunParams, 'Repairs')
        % earlier entries may lack newer fields (e.g. Mode): pad both sides
        old = RunParams.Repairs;
        for fn = setdiff(fieldnames(rep), fieldnames(old))', [old.(fn{1})] = deal([]); end
        for fn = setdiff(fieldnames(old), fieldnames(rep))', rep.(fn{1}) = []; end
        RunParams.Repairs = [old(:)', orderfields(rep, old(1))];
    else
        RunParams.Repairs = rep;
    end
    MBranch = MB; PlotData = PD; %#ok<NASGU>
    tmp = [files{i}(1:end-4) '.tmp_repair.mat'];
    save(tmp, 'MBranch', 'PlotData', 'RunParams', '-v7');
    chk = load(tmp, 'RunParams');
    if ~isfield(chk.RunParams, 'Repairs')
        delete(tmp);
        error('RepairMBranchFromSeeds:badWrite', 'Read-back of %s failed; original left untouched.', tmp);
    end
    movefile(tmp, files{i}, 'f');
    Report(i).written = true;
end

end

%% ------------------------------------------------------------------------
function [Out, E, hf] = run_one(Seed, mvec, turns, maxDMdiv, haltargs, kappa_tol, DoRefine)
Sol.x = Seed.x;
Sol.parameters = Seed.parameters;
if DoRefine
    RefineOut = 1;
    while RefineOut == 1
        RefineOut = local_refine(Sol);
        if RefineOut == 1
            Sol = ExtendinK(Sol, 1);
        end
    end
end
m_max = max(mvec);
[Out, E, hf] = ExtendinM(Sol, mvec, turns, m_max/maxDMdiv, haltargs{:}, kappa_tol);
end

function v = getopt(s, name, default)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

function v = getfield_or(s, name, default)
if isfield(s, name) && ~isempty(s.(name)), v = s.(name); else, v = default; end
end

function RefineOut = local_refine(Sol)
% Same test as BuildMBranchesByAlpha_PSAC.m's local Refine.
x = Sol.x; parameters = Sol.parameters; RefineOut = 0;
if min(abs(x.b)) > 1e-6*max(abs(x.b)), RefineOut = 1; end
if length(x.b) < 6, RefineOut = 1; end
if RefineOut == 0
    E0 = determineE(x, parameters);
    c = reducedtofull(x.b, parameters.sizing, parameters.problem);
    parameters.sizing.K = parameters.sizing.K + 1;
    N = findtensorsize(parameters.sizing.K, parameters.sizing.tau, parameters.problem.SG);
    parameters.sizing.N = N;
    c = settensorsize(c, N);
    x.b = fulltoreduced(c, parameters.sizing, parameters.problem);
    E1 = determineE(x, parameters);
    if abs((E1-E0)/(abs(E1)+abs(E0))) > 1e-8, RefineOut = 1; end
end
end

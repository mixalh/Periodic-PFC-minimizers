function ReproducePaper(varargin)
%REPRODUCEPAPER  Recompute every figure of the paper "Periodic energy
%   minimizers and the phase diagram of the 3D phase field crystal model"
%   from this code alone, as one command run in the repository root:
%
%     INTLAB_ROOT=/path/to/Intlab matlab -batch ReproducePaper
%
%   or REPRODUCEPAPER in a MATLAB session started in the repository root.
%   The stages run in order; each reads and writes .mat files in
%   BuildPhaseDiagram/ (gitignored), so any stage can be rerun on its own
%   once the earlier ones have run. The paper's PNGs are written to Figures/.
%
%     stage        what it does (scripts)                         writes
%     ----------   --------------------------------------------   ------------------------
%     profiles     Table 1 steps 1-2: steepest descent over all   RefinedSols.mat
%                  space groups at m = 1e-4, 1e-3, 1e-2 (alpha =
%                  18 m^2), Newton, canonical forms, continuation
%                  to m = 1e-3 and proofs (FINDMINBYTYPEMULTIM)
%     branches     step 3: continue the profiles in alpha;        AlphaStart.mat
%                  Frank-Kasper phases (223, 136) seeded from
%                  their atom positions and traced by arclength
%                  (BUILDSTARTINGBRANCHES, FINDUNUSUALSPHERESSIMPLE,
%                  TRACESPHEREBRANCHARCLENGTH,
%                  SWAPINARCLENGTHSPHEREBRANCHES)
%     msweeps      step 4: pseudo-arclength continuation in m     MBranch_alpha_*.mat
%                  at every alpha (BUILDMBRANCHESBYALPHA_PSAC,
%                  FILLSIGMASWEEPGAP)
%     boundaries   step 5: trace the phase boundaries             CoexistenceCurves.mat
%                  (BUILDEQUIENERGYCURVES)
%     diagram      phase diagrams, example patterns, energy      FilledPhaseDiagram*.fig,
%                  and length-scale curves                        ConvexHullPhaseDiagram.fig,
%                  (PLOTFILLEDPHASEDIAGRAM, PLOTFILLEDPHASEDIAGRAMLB, Figures/Examples.png,
%                  FINDCOEXISTENCEBRIDGES, PLOTCONVEXHULLPHASEDIAGRAM, Figures/Energy_Curves.png,
%                  PLOTEXAMPLEPATTERNS, PLOTBRANCHCURVES)         Figures/Kappa_Curves.png
%     proofs       step 6: change-of-energy-ordering proofs at    ProofSites.mat,
%                  the boundary points (BUILDPROOFSITES,          ProofResults_Crossings.mat,
%                  RUNCROSSINGPROOFS, PLOTCROSSINGRESULTS)        CrossingResults.fig
%     figures      kappa -> 0 figure (PLOTKAPPATOZERO), the       Figures/*.png
%                  PFC/Ohta-Kawasaki and Landau-Brazovskii
%                  overlays (PLOTPFCVSOKOVERLAY,
%                  PLOTLBLITERATUREOVERLAY, inputs in data/) and
%                  the paper's PNGs (EXPORTPAPERFIGURES)
%
%   REPRODUCEPAPER(Name, Value, ...) options:
%     'From'        first stage to run (default 'profiles')
%     'To'          last stage to run (default 'figures')
%     'Only'        cell array of stages to run, instead of From/To
%     'IntlabRoot'  INTLAB folder for the proofs (default: the environment
%                   variable INTLAB_ROOT)
%     'DryRun'      true: check that every step of the selected stages is on
%                   the path and that INTLAB is found, run nothing
%
%   Example: rerun the proofs and everything after them,
%     ReproducePaper('From', 'proofs')
%
%   REQUIREMENTS: MATLAB with the Parallel Computing, Optimization and
%   Statistics and Machine Learning Toolboxes; INTLAB for the proofs. COST on a 16-core machine (the paper's run): profiles about 1.5 h,
%   branches about 2.5 h, msweeps up to about 30 h, boundaries about 1 h,
%   diagram minutes,
%   proofs about 1100 single-core hours (the 94 sides with a sigma pattern
%   take up to 37 h each on one thread; the rest at most minutes).
%
%   Every figure of the paper except the TikZ sketch (fig:cartoon) is written
%   here, sized for print with axis labels at the caption size
%   (PAPERFIGURESTYLE). The kappa -> 0 figure needs m-sweeps that keep the
%   dilute simple cubic sheet, in BuildPhaseDiagram/PriorRun_Mar2026/
%   ExperimentResults (see PLOTKAPPATOZERO).
%
%   See also RUNCROSSINGPROOFS, EXPORTPAPERFIGURES.

Stages = {'profiles', 'branches', 'msweeps', 'boundaries', 'diagram', 'proofs', 'figures'};

ip = inputParser;
ip.addParameter('From', Stages{1}, @(s) any(strcmp(s, Stages)));
ip.addParameter('To', Stages{end}, @(s) any(strcmp(s, Stages)));
ip.addParameter('Only', {}, @(c) iscellstr(c) && all(ismember(c, Stages)));
ip.addParameter('IntlabRoot', '', @(s) ischar(s) || isstring(s));
ip.addParameter('DryRun', false, @islogical);
ip.parse(varargin{:});
opt = ip.Results;

if isempty(opt.Only)
    todo = Stages(find(strcmp(Stages, opt.From)):find(strcmp(Stages, opt.To)));
else
    todo = Stages(ismember(Stages, opt.Only));
end
if ~isempty(opt.IntlabRoot)
    setenv('INTLAB_ROOT', char(opt.IntlabRoot));
end

CodeRoot = fileparts(mfilename('fullpath'));
BPD = fullfile(CodeRoot, 'BuildPhaseDiagram');
addpath(genpath(CodeRoot));
rmpath(genpath(fullfile(CodeRoot, '.git')));
cd(BPD);

if opt.DryRun
    local_dry_run(todo, CodeRoot);
    return
end

tAll = tic;
for s = todo
    local_banner(s{1});
    t0 = tic;
    switch s{1}
        case 'profiles'
            local_pool(CodeRoot);
            local_script(BPD, 'FindMinByTypeMultiM');
            local_expect(BPD, 'RefinedSols.mat');

        case 'branches'
            local_pool(CodeRoot);
            local_script(BPD, 'BuildStartingBranches');
            local_script(BPD, 'FindUnusualSpheresSimple');
            local_expect(BPD, 'UnusualSpheresSimple_Results.mat');
            local_script(BPD, 'TraceSphereBranchArclength');
            local_sigma_start_gap(BPD);
            local_script(BPD, 'SwapInArclengthSphereBranches');
            local_script(BPD, 'PrepareMBranchesForSphereRerun');
            local_expect(BPD, 'AlphaStart.mat');

        case 'msweeps'
            local_pool(CodeRoot);
            local_script(BPD, 'BuildMBranchesByAlpha_PSAC');
            local_script(BPD, 'FillSigmaSweepGap');
            % caches built from the m-sweeps are now stale
            local_delete(BPD, {'EnergySurface.mat', 'CoexistenceBridges.mat'});
            local_expect(BPD, 'MBranch_alpha_*.mat');

        case 'boundaries'
            local_pool(CodeRoot);
            local_script(BPD, 'BuildEquiEnergyCurves');
            local_expect(BPD, 'CoexistenceCurves.mat');

        case 'diagram'
            local_script(BPD, 'PlotFilledPhaseDiagram');      % also builds EnergySurface.mat
            local_script(BPD, 'PlotFilledPhaseDiagramLB');
            cd(BPD); FindCoexistenceBridges([], 'CoexistenceBridges.mat', true);
            local_script(BPD, 'PlotConvexHullPhaseDiagram');
            local_script(BPD, 'PlotExamplePatterns');
            local_script(BPD, 'PlotBranchCurves');
            local_expect(BPD, {'FilledPhaseDiagram.fig', 'FilledPhaseDiagramLB.fig', 'ConvexHullPhaseDiagram.fig'});

        case 'proofs'
            local_script(BPD, 'BuildProofSites');
            local_script(BPD, 'RunCrossingProofs');         % starts INTLAB on the pool
            local_script(BPD, 'PlotCrossingResults');
            local_expect(BPD, {'ProofResults_Crossings.mat', 'CrossingResults.fig'});

        case 'figures'
            local_script(BPD, 'PlotKappaToZero');
            local_script(BPD, 'PlotPFCvsOKOverlay');
            local_script(BPD, 'PlotLBLiteratureOverlay');
            local_script(BPD, 'ExportPaperFigures');
    end
    fprintf('\nStage %s done in %.1f h.\n', s{1}, toc(t0) / 3600);
end
cd(BPD);
fprintf('\nReproducePaper: stages %s done in %.1f h.\n', strjoin(todo, ', '), toc(tAll) / 3600);
end

%% ========================================================================
function local_script(BPD, name)
% Run a pipeline script in this function's own workspace (many scripts start
% with clear), from BuildPhaseDiagram/, and come back there afterwards. The
% script's clear also wipes BPD here, so the folder is found again from this
% file's location.
cd(BPD);
fprintf('\n--- %s\n', name);
eval(name);
cd(fullfile(fileparts(mfilename('fullpath')), 'BuildPhaseDiagram'));
end

%% ========================================================================
function local_sigma_start_gap(BPD)
% SG 136's starting branch has a gap at alpha 0.20-0.31 (a fold that the
% arclength walk outruns): fill it from the 136/229 phase boundary, traced
% here on its own, then bootstrap the sliver below that boundary's alpha
% range (FILLSPHEREBRANCHFROMCOEXISTENCECURVE, EXTENDSPHEREBRANCHBYBOOTSTRAP).
cd(BPD);
fprintf('\n--- SG 136 starting-branch gap: trace 229/136, fill, bootstrap\n');
TO = struct('DoDown', true, 'DoUp', true, 'MaxDs', 1e-2);
C = TraceSinglePairCoexistenceCurve(229, 136, 0.31010335, 0.33545, TO);
if isempty(C) || ~C.LandOK
    error('ReproducePaper:curve136_229', 'Could not trace the 229/136 boundary for the SG 136 gap fill.');
end
FillSphereBranchFromCoexistenceCurve(136, 229, struct('Direction', 'down', 'Curve', C));
ExtendSphereBranchByBootstrap(136, struct('Direction', 'down'));
cd(BPD);
end

%% ========================================================================
function local_pool(CodeRoot)
% Open a pool if needed and put the code on every worker's path (a fresh
% pool's workers do not reliably inherit the client path).
p = gcp('nocreate');
if isempty(p)
    p = parpool;
end
pctRunOnAll(sprintf('addpath(genpath(''%s''));', CodeRoot));
fprintf('%d pool worker(s) have %s on the path.\n', p.NumWorkers, CodeRoot);
end

%% ========================================================================
function local_expect(BPD, files)
files = cellstr(files);
for f = files(:)'
    if isempty(dir(fullfile(BPD, f{1})))
        error('ReproducePaper:missingOutput', 'Expected output %s was not written.', f{1});
    end
end
end

%% ========================================================================
function local_delete(BPD, files)
for f = files(:)'
    p = fullfile(BPD, f{1});
    if isfile(p)
        delete(p);
        fprintf('Deleted stale %s\n', f{1});
    end
end
end

%% ========================================================================
function local_banner(name)
fprintf('\n==================== %s ====================\n', upper(name));
end

%% ========================================================================
function local_dry_run(todo, CodeRoot)
% Every script or function a stage calls must resolve to a file in this repository.
Steps = struct( ...
    'profiles',   {{'FindMinByTypeMultiM', 'FindMinByType', 'ContinueInParamsPC', 'VerifyStartingProfiles'}}, ...
    'branches',   {{'BuildStartingBranches', 'FindUnusualSpheresSimple', 'TraceSphereBranchArclength', 'TraceSinglePairCoexistenceCurve', ...
                    'FillSphereBranchFromCoexistenceCurve', 'ExtendSphereBranchByBootstrap', ...
                    'SwapInArclengthSphereBranches', 'PrepareMBranchesForSphereRerun'}}, ...
    'msweeps',    {{'BuildMBranchesByAlpha_PSAC', 'FillSigmaSweepGap', 'RepairMBranchFromSeeds'}}, ...
    'boundaries', {{'BuildEquiEnergyCurves', 'TraceSinglePairCoexistenceCurve'}}, ...
    'diagram',    {{'PlotFilledPhaseDiagram', 'PlotFilledPhaseDiagramLB', 'FindCoexistenceBridges', ...
                    'PlotConvexHullPhaseDiagram', 'PlotExamplePatterns', 'PlotBranchCurves', 'PaperFigureStyle'}}, ...
    'proofs',     {{'BuildProofSites', 'RunCrossingProofs', 'StartProofPool', 'ProveCrossing', 'PlotCrossingResults'}}, ...
    'figures',    {{'PlotKappaToZero', 'PlotPFCvsOKOverlay', 'PlotLBLiteratureOverlay', 'ExportPaperFigures'}});
ok = true;
for s = todo
    for f = Steps.(s{1})
        w = which(f{1});
        good = ~isempty(w) && startsWith(w, CodeRoot);
        ok = ok && good;
        fprintf('%-11s %-38s %s\n', s{1}, f{1}, ternary(good, w(numel(CodeRoot)+2:end), 'NOT FOUND'));
    end
end
if any(strcmp(todo, 'proofs'))
    r = getenv('INTLAB_ROOT');
    if isempty(r)
        fprintf('INTLAB: INTLAB_ROOT not set; the proofs need it.\n');
        ok = false;
    elseif isfile(fullfile(r, 'startintlab.m'))
        fprintf('INTLAB: %s\n', r);
    else
        fprintf('INTLAB: no startintlab.m in %s\n', r);
        ok = false;
    end
end
if ok
    fprintf('\nDry run: every step resolves.\n');
else
    error('ReproducePaper:dryRun', 'Dry run: some steps do not resolve (see above).');
end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end

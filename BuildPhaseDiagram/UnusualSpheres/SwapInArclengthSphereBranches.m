% SwapInArclengthSphereBranches.m
% Splices the arclength-derived sphere branches
% (AlphaStart_Spheres_arclength.mat, from TraceSphereBranchArclength.m)
% into AlphaStart.mat IN PLACE OF the current (hop-chain-derived) entries
% for the SAME SGs, leaving every other phase's branch untouched. Generic
% over whatever SGs TraceSphereBranchArclength.m produced (SG 223/136 via
% the hop-chain's replacement; SG 194/HCP has no hop-chain predecessor, so
% it is simply APPENDED as a new AlphaBranch entry the first time this is
% run with HCP included -- see the "APPENDING" warning branch below).
%
% Non-destructive: backs up the current AlphaStart.mat before touching it.
% Run this ONLY after you've compared AlphaStart_Spheres_arclength.mat
% against the current AlphaStart_Spheres.mat (e.g.
% CheckSphereStartingBranchJumps('AlphaStart_Spheres_arclength.mat')) and
% are happy with it.
%
% AFTER RUNNING THIS, rerun the rest of the pipeline from
% PrepareMBranchesForSphereRerun.m onward (that script moves aside any
% already-computed MBranch_alpha_*.mat at checkpoints where a sphere
% branch landed, so BuildMBranchesByAlpha_PSAC.m recomputes exactly those
% and nothing else):
%   PrepareMBranchesForSphereRerun.m
%   BuildMBranchesByAlpha_PSAC.m
%   BuildEquiEnergyCurves.m and the plotting stages of ReproducePaper
%
% INPUT   AlphaStart.mat                     (AlphaBranch, RunParams)
%         AlphaStart_Spheres_arclength.mat   (SphereBranch, alpha_targets,
%                                              RunParamsSpheres)
% OUTPUT  AlphaStart_pre-arclength-swap.mat  -- untouched backup of
%            AlphaStart.mat as found (safe to roll back to)
%         AlphaStart.mat                    -- OVERWRITTEN: SG 223/136
%            entries replaced, everything else byte-for-byte unchanged

clear;
CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(CodeRoot));
BuildPhaseDiagramDir = fullfile(CodeRoot, 'BuildPhaseDiagram');
cd(BuildPhaseDiagramDir);

alphastart_file  = fullfile(BuildPhaseDiagramDir, 'AlphaStart.mat');
arclength_file   = fullfile(BuildPhaseDiagramDir, 'AlphaStart_Spheres_arclength.mat');

if ~exist(alphastart_file, 'file')
    error('SwapInArclengthSphereBranches:noAlphaStart', '%s not found.', alphastart_file);
end
if ~exist(arclength_file, 'file')
    error('SwapInArclengthSphereBranches:noArclengthFile', ...
        '%s not found -- run TraceSphereBranchArclength.m first.', arclength_file);
end

AS = load(alphastart_file, 'AlphaBranch', 'RunParams');
AlphaBranch = AS.AlphaBranch;
RunParams   = AS.RunParams;

AL = load(arclength_file, 'SphereBranch', 'alpha_targets', 'RunParamsSpheres');
SphereBranchNew   = AL.SphereBranch;
alpha_targets_new = AL.alpha_targets;

% Consistency check: the arclength file's master grid must match the
% current AlphaStart.mat's -- otherwise the two were built from different
% BuildStartingBranches.m runs and splicing them would silently misalign
% every checkpoint.
n_alpha_current = length(AlphaBranch(1).branch);
alpha_targets_current = zeros(n_alpha_current, 1);
for i = 1:n_alpha_current
    alpha_targets_current(i) = AlphaBranch(1).branch(i).parameters.problem.alpha;
end
if numel(alpha_targets_current) ~= numel(alpha_targets_new) || ...
        max(abs(alpha_targets_current(:) - alpha_targets_new(:))) > 1e-10
    error('SwapInArclengthSphereBranches:gridMismatch', ...
        ['Master alpha grid in %s does not match the one in %s -- ', ...
         'these were built from different runs. Rerun TraceSphereBranchArclength.m ', ...
         'against the CURRENT AlphaStart.mat first.'], arclength_file, alphastart_file);
end

% Non-destructive backup BEFORE touching AlphaStart.mat.
backup_file = fullfile(BuildPhaseDiagramDir, 'AlphaStart_pre-arclength-swap.mat');
copyfile(alphastart_file, backup_file);
fprintf('Backed up %s -> %s\n', alphastart_file, backup_file);

current_SGs = [AlphaBranch.SG];
new_SGs     = [SphereBranchNew.SG];

n_replaced = 0;
for j = 1:numel(new_SGs)
    SG = new_SGs(j);
    idx = find(current_SGs == SG, 1);
    if isempty(idx)
        warning('SwapInArclengthSphereBranches:sgNotFound', ...
            'SG %d (from %s) not found among the current AlphaBranch entries -- APPENDING it as a new entry.', ...
            SG, arclength_file);
        AlphaBranch(end+1) = struct('branch', SphereBranchNew(j).branch, 'SG', SG); %#ok<AGROW>
    else
        n_old = sum(arrayfun(@(e) ~isempty(e.x), AlphaBranch(idx).branch));
        n_new = sum(arrayfun(@(e) ~isempty(e.x), SphereBranchNew(j).branch));
        fprintf('Replacing SG %d: %d/%d checkpoint(s) (old, hop-chain) -> %d/%d checkpoint(s) (new, arclength)\n', ...
            SG, n_old, n_alpha_current, n_new, n_alpha_current);
        AlphaBranch(idx).branch = SphereBranchNew(j).branch;
    end
    n_replaced = n_replaced + 1;
end

RunParams.Spheres = AL.RunParamsSpheres;

save(alphastart_file, 'AlphaBranch', 'RunParams');
fprintf('\nSwapped %d SG branch(es) (%s) into %s.\n', n_replaced, mat2str(new_SGs), alphastart_file);
fprintf('Every other phase''s branch is untouched.\n');
fprintf('\nNext: rerun PrepareMBranchesForSphereRerun.m, then BuildMBranchesByAlpha_PSAC.m,\n');
fprintf('BuildEquiEnergyCurves.m and the plotting stages (ReproducePaper does this).\n');

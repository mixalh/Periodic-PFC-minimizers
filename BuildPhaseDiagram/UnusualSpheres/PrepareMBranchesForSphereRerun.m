% PrepareMBranchesForSphereRerun.m
% BuildMBranchesByAlpha_PSAC.m (step 5) skips any alpha checkpoint whose
% MBranch_alpha_<alpha>.mat already exists -- efficient on a normal
% re-run, but it means simply re-running that script after merging A15/
% sigma into AlphaStart.mat (MergeUnusualSpheresIntoAlphaBranch.m) would
% silently skip every checkpoint already processed for the OTHER phases,
% and the sphere data at those checkpoints would never get swept out at
% all -- no error, it just quietly never happens.
%
% This clears the way for JUST those checkpoints, non-destructively: for
% every alpha checkpoint where a sphere branch (SG 223/136) actually
% landed (see MergeUnusualSpheresIntoAlphaBranch.m), if
% MBranch_alpha_<alpha>.mat (or its _refined variant) already exists,
% rename it aside (append _pre-spheres) rather than delete it. Re-running
% BuildMBranchesByAlpha_PSAC.m afterward then recomputes exactly those
% checkpoints -- the other, already-cheap phases get recomputed alongside
% (their own Newton solves cost little; the sphere SGs are what actually
% cost time) -- and continues to skip every checkpoint untouched by
% spheres, preserving all of that already-computed data ("adding to the
% existing data", not redoing it).
%
% INPUT   AlphaStart.mat            (AlphaBranch -- must already include the
%                                     merged sphere branches)
%         MBranch_alpha_*.mat       (whatever step 5 has already produced)
% OUTPUT  MBranch_alpha_<alpha>_pre-spheres.mat  -- renamed-aside copies of
%                                     any MBranch file cleared for rerun
%         (the corresponding MBranch_alpha_<alpha>.mat / _refined.mat are
%          gone from their original names so BuildMBranchesByAlpha_PSAC.m
%          will recompute them -- the backup above is what makes this
%          reversible: nothing is deleted, only renamed)

clear;
CodeRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(CodeRoot));
cd(fullfile(CodeRoot, 'BuildPhaseDiagram'));

%% Options
SphereSGs = [223, 136, 194];   % which SGs in AlphaBranch count as "sphere" branches

%% Load
if ~isfile('AlphaStart.mat')
    error('PrepareMBranchesForSphereRerun:noAlphaStart', ...
        'AlphaStart.mat not found -- run BuildStartingBranches.m and MergeUnusualSpheresIntoAlphaBranch.m first.');
end

S = load('AlphaStart.mat', 'AlphaBranch');
AlphaBranch = S.AlphaBranch;

sphere_j = find(ismember([AlphaBranch.SG], SphereSGs));
if isempty(sphere_j)
    error('PrepareMBranchesForSphereRerun:noSphereBranches', ...
        'No SG in AlphaBranch matches SphereSGs=%s -- has MergeUnusualSpheresIntoAlphaBranch.m run yet?', ...
        mat2str(SphereSGs));
end
fprintf('Sphere branch(es) found at AlphaBranch index/indices: %s (SG %s)\n', ...
    mat2str(sphere_j), mat2str([AlphaBranch(sphere_j).SG]));

n_alpha = length(AlphaBranch(1).branch);
alpha_targets = zeros(n_alpha, 1);
for i = 1:n_alpha
    alpha_targets(i) = AlphaBranch(1).branch(i).parameters.problem.alpha;
end

%% Clear the way, checkpoint by checkpoint
n_has_sphere = 0;
n_cleared    = 0;

for idx = 1:n_alpha
    has_sphere = false;
    for j = sphere_j
        if idx <= numel(AlphaBranch(j).branch) && ~isempty(AlphaBranch(j).branch(idx).x)
            has_sphere = true;
            break;
        end
    end
    if ~has_sphere
        continue;
    end
    n_has_sphere = n_has_sphere + 1;

    alpha_i = alpha_targets(idx);
    filename         = sprintf('MBranch_alpha_%.8f.mat', alpha_i);
    refined_filename = sprintf('MBranch_alpha_%.8f_refined.mat', alpha_i);

    for fn = {filename, refined_filename}
        f = fn{1};
        % isfile(), not exist(f,'file') -- exist() also searches the whole
        % MATLAB path (addpath(genpath(CodeRoot)) above puts ALL of the repository
        % on it, not just this folder), so a stray same-named file
        % elsewhere on the path makes exist() return true while movefile
        % (which only resolves a bare name against pwd) can't find it --
        % confirmed directly: 304 loose MBranch_alpha_*.mat files sitting
        % in the repository root itself (one level up from here) tripped exactly this,
        % crashing on alpha=0.000018 with "No matching files named ...
        % were found" despite the file "existing" by exist()'s path search.
        if ~isfile(f)
            continue;
        end
        backup = strrep(f, '.mat', '_pre-spheres.mat');
        if isfile(backup)
            fprintf('  %s: backup %s already exists -- leaving both as-is (already prepared).\n', f, backup);
            continue;
        end
        movefile(f, backup);
        fprintf('  %s -> %s\n', f, backup);
        n_cleared = n_cleared + 1;
    end
end

fprintf('\n%d of %d alpha checkpoints have sphere data; %d existing MBranch file(s) moved aside for rerun.\n', ...
    n_has_sphere, n_alpha, n_cleared);
fprintf('Now run BuildMBranchesByAlpha_PSAC.m -- it will recompute exactly those checkpoints and skip the rest.\n');

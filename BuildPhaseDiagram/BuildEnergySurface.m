function Surface = BuildEnergySurface(mbranch_dir, cache_file, force_rebuild)
%BUILDENERGYSURFACE  Loads every MBranch_alpha_*.mat file (FINDMBRANCHFILES.M)
%   and extracts, per alpha, each SG's own energy on the SAME shared grid
%   (MBranch(1).m / MBranch(i).E -- the proven-robust representation used
%   by FINDPAIRCROSSINGATALPHA.M, NOT each SG's independently-sampled
%   PlotData trajectory, which caused spurious cross-grid interpolation
%   artifacts there). Only .SG/.m/.E are kept -- .branch (solution
%   profiles, parameters with embedded function handles) is discarded
%   immediately after each file is loaded, so this never holds more than
%   one full MBranch file in memory at a time.
%
%   Together these per-alpha (m, SG, E) slices form a lightweight,
%   evaluable energy surface E(alpha, m, SG): EVALENERGYSURFACEAT.M
%   interpolates within the nearest one or two alpha slices to answer
%   "what is SG's energy near (alpha, m)", used by
%   PLOTEQUIENERGYVSINTERSECTIONS.M to check whether a point on a traced
%   equi-energy curve is still the GLOBAL minimum over every computed SG
%   there (a genuine phase-diagram boundary point) or some other,
%   uninvolved SG has already won underneath it.
%
%   CACHE_FILE (default 'EnergySurface.mat'): this is the expensive step
%   (loading every MBranch file) BUILDDIAGRAM.m's own PhaseDiagramCache.mat
%   is built to avoid redoing -- same idea here. Loaded instead of rebuilt
%   when it already exists, unless FORCE_REBUILD (default false) is true.
%
%   OUTPUT  Surface(k).alpha  - this file's alpha (scalar)
%           Surface(k).m      - shared m-grid, MBranch(1).m (row)
%           Surface(k).SG     - SG id per row of .E (row)
%           Surface(k).E      - nSG x numel(m), NaN-padded past whichever
%                                SG's own MBranch(i).E ran short (an
%                                UnusualSpheres phase that stopped early)
%
%   See also EVALENERGYSURFACEAT, FINDPAIRCROSSINGATALPHA, FINDMBRANCHFILES,
%   PLOTEQUIENERGYVSINTERSECTIONS.

if nargin < 1 || isempty(mbranch_dir)
    mbranch_dir = '';
end
if nargin < 2 || isempty(cache_file)
    cache_file = 'EnergySurface.mat';
end
if nargin < 3 || isempty(force_rebuild)
    force_rebuild = false;
end

if ~force_rebuild && exist(cache_file, 'file')
    d = load(cache_file, 'Surface');
    if isfield(d, 'Surface')
        Surface = d.Surface;
        fprintf('Loaded cached energy surface from %s (%d alpha slice(s)).\n', ...
            cache_file, numel(Surface));
        return;
    end
end

[mbranch_root, files] = FindMBranchFiles(mbranch_dir);
nfiles = numel(files);
if nfiles == 0
    error('BuildEnergySurface:noFiles', 'No MBranch_alpha_*.mat files found.');
end

Surface = repmat(struct('alpha', NaN, 'm', [], 'SG', [], 'E', []), 1, nfiles);

fprintf('Building energy surface from %d MBranch file(s)...\n', nfiles);
for i = 1:nfiles
    fname = fullfile(mbranch_root, files(i).name);
    data = load(fname, 'MBranch');
    MB = data.MBranch;

    m = MB(1).m(:)';
    nSG = numel(MB);
    SG = [MB.SG];
    E = nan(nSG, numel(m));
    for j = 1:nSG
        Ej = MB(j).E(:)';
        n = min(numel(Ej), numel(m));
        E(j, 1:n) = Ej(1:n);
    end
    alpha = MB(1).branch(1).parameters.problem.alpha;

    Surface(i) = struct('alpha', alpha, 'm', m, 'SG', SG, 'E', E);
    clear data MB;
end

save(cache_file, 'Surface', '-v7.3');
fprintf('Saved energy surface to %s.\n', cache_file);

end

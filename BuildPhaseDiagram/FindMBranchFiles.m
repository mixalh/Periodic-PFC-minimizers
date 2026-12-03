function [mbranch_root, mbranch_files] = FindMBranchFiles(mbranch_dir)
%FINDMBRANCHFILES  Locate MBranch_alpha_*.mat files: check MBRANCH_DIR (if
%   nonempty), then the current directory, then Data/, in that order,
%   stopping at the first directory that has any.
%
%   [MBRANCH_ROOT, MBRANCH_FILES] = FINDMBRANCHFILES(MBRANCH_DIR) returns
%   the directory that had them and the DIR() listing (name, date, bytes,
%   datenum) -- pure file-listing, no loading, so it's cheap enough to use
%   both for the real load in BUILDPHASEDIAGRAMDATA and for cache-
%   invalidation signatures in BUILDDIAGRAM (comparing file lists/mtimes
%   without touching file contents).
%
%   Whenever a file has a "_refined.mat" companion (see
%   REFINESPHERECORNERBRANCHES.m -- e.g. MBranch_alpha_X.mat and
%   MBranch_alpha_X_refined.mat both present), only the refined one is
%   returned: it is a full drop-in replacement for that alpha (same
%   MBranch/PlotData/RunParams variable names, same SGs untouched by the
%   refinement pass through as-is, only the targeted SG/m-range improved),
%   not an addition, so every caller of this function automatically picks
%   up refined data without needing its own logic for it.
%
%   See also BUILDPHASEDIAGRAMDATA, BUILDDIAGRAM, BUILDENERGYINTERSECTIONS,
%   REFINESPHERECORNERBRANCHES.

search_dirs = {mbranch_dir, '.', 'Data'};
mbranch_root = '';
mbranch_files = [];

for d = 1:numel(search_dirs)
    if isempty(search_dirs{d})
        continue;
    end
    files = dir(fullfile(search_dirs{d}, 'MBranch_alpha_*.mat'));
    if ~isempty(files)
        mbranch_root = search_dirs{d};
        mbranch_files = prefer_refined(files);
        return;
    end
end

end

function files_out = prefer_refined(files)
%PREFER_REFINED  Drop any base file that has a "_refined.mat" companion
%   present in the same listing; keep everything else (refined files,
%   and base files with no refined companion) unchanged.
names = {files.name};
is_refined = ~cellfun('isempty', regexp(names, '_refined\.mat$', 'once'));
refined_bases = regexprep(names(is_refined), '_refined\.mat$', '.mat');

keep = true(size(names));
for i = 1:numel(names)
    if ~is_refined(i) && any(strcmp(names{i}, refined_bases))
        keep(i) = false;
    end
end
files_out = files(keep);
end

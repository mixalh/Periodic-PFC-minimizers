function [mbranch_root, names, alphas] = ParseMBranchAlphas()
%PARSEMBRANCHALPHAS  Lists every MBranch_alpha_*.mat file (preferring
%   "_refined" companions, via FINDMBRANCHFILES.M) together with the
%   alpha value each filename encodes -- parsed from the name itself
%   (e.g. MBranch_alpha_0.31959879.mat), not by loading the file, so
%   searching/matching by alpha is cheap even with hundreds of files.
%
%   OUTPUT  mbranch_root - directory the files live in
%           names        - cell array of file names (unsorted, same
%                           order as dir())
%           alphas       - matching vector of each name's parsed alpha
%
%   See also FINDMBRANCHFILES, BUILDEQUIENERGYCURVES, CLASSIFYCURVEMINIMALITY.

[mbranch_root, files] = FindMBranchFiles('');
if isempty(files)
    error('ParseMBranchAlphas:noMBranch', 'No MBranch_alpha_*.mat files found.');
end

names = {files.name};
alphas = nan(1, numel(names));
for i = 1:numel(names)
    tok = regexp(names{i}, 'MBranch_alpha_([0-9.eE+-]+)(?:_refined)?\.mat$', 'tokens', 'once');
    if ~isempty(tok)
        alphas(i) = str2double(tok{1});
    end
end
end

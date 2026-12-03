function [RawSols, SGSols, BestSols] = FindMinByType(alpha, m, opts, sd_opts)
%FINDMINBYTYPE  Search all crystallographic types for PFC minimisers.
%
%   [RAWSOLS, SGSOLS, BESTSOLS] = FINDMINBYTYPE(ALPHA, M) runs FINDMINSD and
%   REFINESDSOLS over each crystallographic system separately, then calls
%   REDUCETOCANONICAL to produce a deduplicated set of starting solutions.
%
%   INPUTS
%     alpha   - bifurcation parameter
%     m       - mean density
%     opts    - options passed to FindMinSD  (optional)
%     sd_opts - options passed to SteepestDescent inside FindMinSD (optional)
%
%   OUTPUTS
%     RAWSOLS  - struct with fields lowdim / ortho / tetra / trig / hex / cubic.
%                Each field is the raw struct array returned by FINDMINSD.
%     SGSOLS   - struct with the same fields, each holding the output of
%                REFINESDSOLS (Newton-refined solutions grouped by SG).
%     BESTSOLS - struct array of canonical representatives, one per distinct
%                crystal structure, ready for BuildStartingBranches.  Fields:
%                  .SG          canonical space group
%                  .x           solution (.b, .kappa)
%                  .parameters  parameters struct
%                  .E           energy
%
%   Results are saved to  FindMinByType_alpha<ALPHA>.mat  (all variables).
%   BestSols is also written to  RefinedSols.mat  for BuildStartingBranches.
%
%   SPACE-GROUP RANGES
%     Low-dimensional   -17:-3 and 0   (2D / 1D)
%     Orthorhombic      16-24, 47-74
%     Tetragonal        81-98, 111-142
%     Trigonal          147-155, 162-167
%     Hexagonal         174-182, 187-194
%     Cubic             195-230
%
%   See also FINDMINSD, REFINESDSOLS, REDUCETOCANONICAL.

if nargin < 3 || isempty(opts),    opts    = struct(); end
if nargin < 4 || isempty(sd_opts), sd_opts = struct(); end

% Whether to run VerifyStartingProfiles before reduction (default: true).
DoVerify   = fmbopt(opts, 'DoVerify',  true);
VerifyOpts = fmbopt(opts, 'VerifyOpts', struct());

% =========================================================================
%  Space-group lists by crystal system
% =========================================================================
SGv.lowdim = [(-17:-3)  0]';
SGv.ortho  = [(16:24)   (47:74)]';
SGv.tetra  = [(81:98)   (111:142)]';
SGv.trig   = [(147:155) (162:167)]';
SGv.hex    = [(174:182) (187:194)]';
SGv.cubic  = (195:230)';

types = {'lowdim', 'ortho', 'tetra', 'trig', 'hex', 'cubic'};

labels = struct( ...
    'lowdim', 'Low-dimensional (2D/1D)', ...
    'ortho',  'Orthorhombic', ...
    'tetra',  'Tetragonal', ...
    'trig',   'Trigonal', ...
    'hex',    'Hexagonal', ...
    'cubic',  'Cubic');

% =========================================================================
%  Run each type
% =========================================================================
fprintf('FindMinByType:  alpha = %.4e   m = %.4e\n\n', alpha, m);

RawSols = struct();
SGSols  = struct();

for k = 1:length(types)
    t = types{k};
    fprintf('\n%s\n%s  (%d groups)\n%s\n', ...
            repmat('=',1,50), labels.(t), length(SGv.(t)), repmat('=',1,50));

    raw = FindMinSD(alpha, m, SGv.(t), opts, sd_opts);
    RawSols.(t) = raw;

    if ~isempty(raw)
        SGSols.(t) = RefineSDSols(raw);
    else
        SGSols.(t) = [];
    end
end

% =========================================================================
%  Verify all candidates before reduction
%  Run checksol on every RefineSDSols output, filter out non-minimisers
%  (Morse index != 0) and failed proofs, then let ReduceToCanonical pick
%  the best representative from the surviving verified candidates.
% =========================================================================
% Keep the raw (pre-verification) flat list for must-have fallback below.
AllCandidatesRaw = flatten_sgsols(SGSols);
AllCandidates    = AllCandidatesRaw;

if DoVerify && ~isempty(AllCandidates)
    fprintf('\n%s\nVerifying %d candidate(s) before reduction...\n%s\n', ...
            repmat('=',1,50), numel(AllCandidates), repmat('=',1,50));
    % Energy deduplication is suppressed here: ReduceToCanonical handles
    % grouping by (kappa, energy) and picks the canonical representative.
    vopts          = VerifyOpts;
    vopts.SaveFile = '';
    vopts.DoDedup  = false;
    AllCandidates  = VerifyStartingProfiles(AllCandidates, vopts);
end

% =========================================================================
%  Reduce to canonical representatives
% =========================================================================
fprintf('\n%s\nReducing to canonical structures...\n%s\n', ...
        repmat('=',1,50), repmat('=',1,50));

BestSols = ReduceToCanonical(AllCandidates);

% Apply per-type limits: best N unique SGs by energy.
%   ortho / tetra / cubic : 5
%   lowdim / trig / hex   : 3
limits = struct('lowdim', 3, 'ortho', 5, 'tetra', 5, 'trig', 3, 'hex', 3, 'cubic', 5);
BestSols = trim_by_type(BestSols, limits);

% =========================================================================
%  Must-have space groups
%  These physically important structures are always included regardless of
%  whether they won the energy competition or passed the Morse-index filter.
%  For any SG in the list not already represented in BestSols, add the
%  lowest-energy candidate from the raw (pre-verification) pool.
% =========================================================================
mustHaveSGs = [-17, -12, -11, 0, 70, 194, 221, 225, 227, 229, 230];
presentSGs  = [BestSols.SG];
nAdded      = 0;

for k = 1:length(mustHaveSGs)
    sg = mustHaveSGs(k);
    if ismember(sg, presentSGs)
        continue;
    end

    idx = find([AllCandidatesRaw.SG] == sg);
    if isempty(idx)
        fprintf('Must-have SG %4d: no candidate found in search.\n', sg);
        continue;
    end

    % Among all raw candidates for this SG, pick the lowest energy one.
    [~, best] = min([AllCandidatesRaw(idx).E]);
    sol = AllCandidatesRaw(idx(best));

    nAdded              = nAdded + 1;
    BestSols(end+1).SG         = sol.SG;         %#ok<AGROW>
    BestSols(end).x            = sol.x;
    BestSols(end).parameters   = sol.parameters;
    BestSols(end).E            = sol.E;
    fprintf('Must-have SG %4d: added  E=%+.6e\n', sg, sol.E);
end

if nAdded > 0
    [~, ord] = sort([BestSols.E]);
    BestSols = BestSols(ord);
end

% =========================================================================
%  Clean up: remove non-must-have entries whose energy is already covered
%  by a must-have entry.  This eliminates e.g. SG 228 when SG 229 has been
%  added at the same energy.
% =========================================================================
Es          = [BestSols.E];
isMustHave  = ismember([BestSols.SG], mustHaveSGs);
keep        = true(1, numel(BestSols));

for k = 1:numel(BestSols)
    if isMustHave(k), continue; end          % must-have entries always kept
    rel = abs(Es - Es(k)) / max(abs(Es(k)), 1e-30);
    if any(isMustHave & rel < 1e-6)          % a must-have covers this energy
        keep(k) = false;
        fprintf('Removed SG %4d (E=%+.6e): superseded by must-have entry.\n', ...
                BestSols(k).SG, BestSols(k).E);
    end
end
BestSols = BestSols(keep);

% =========================================================================
%  Save
% =========================================================================
% RunParams records the parameters actually controlling this run: the raw
% opts/sd_opts/VerifyOpts as supplied by the caller (empty fields mean
% FindMinSD/SteepestDescent/VerifyStartingProfiles used their own internal
% defaults -- see get_run_provenance's git_commit to pin down what those
% defaults were at the time), plus the hardcoded selection constants below.
RunParams = struct( ...
    'opts', opts, 'sd_opts', sd_opts, 'VerifyOpts', VerifyOpts, ...
    'DoVerify', DoVerify, 'mustHaveSGs', mustHaveSGs, 'limits', limits, ...
    'Provenance', get_run_provenance());

fname = sprintf('FindMinByType_alpha%.0e.mat', alpha);
save(fname, 'alpha', 'm', 'RawSols', 'SGSols', 'BestSols', 'RunParams');
fprintf('\nSaved to %s\n', fname);

% Also write RefinedSols.mat for direct use by BuildStartingBranches.
save('RefinedSols.mat', 'BestSols', 'RunParams');
fprintf('Saved BestSols to RefinedSols.mat\n');

end

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function BestSols = trim_by_type(BestSols, limits)
%TRIM_BY_TYPE  Keep the best N unique SGs per crystal type.
%
%   Within each crystal type:
%     1. If a SG appears more than once, keep only its lowest-energy instance.
%     2. Sort by energy and keep the top limits.<type> entries.

if isempty(BestSols), return; end

type_names = {'lowdim', 'ortho', 'tetra', 'trig', 'hex', 'cubic'};
N    = numel(BestSols);
keep = false(1, N);

for ti = 1:numel(type_names)
    t    = type_names{ti};
    mask = false(1, N);
    for i = 1:N
        mask(i) = strcmp(sg_crystal_type(BestSols(i).SG), t);
    end
    idx = find(mask);
    if isempty(idx), continue; end

    % Step 1: for each unique SG, keep only the lowest-energy instance.
    sgs        = [BestSols(idx).SG];
    Es         = [BestSols(idx).E];
    unique_sgs = unique(sgs);
    best_idx   = zeros(1, numel(unique_sgs));
    for k = 1:numel(unique_sgs)
        in_sg          = idx(sgs == unique_sgs(k));
        [~, local_best] = min([BestSols(in_sg).E]);
        best_idx(k)    = in_sg(local_best);
    end

    % Step 2: sort by energy, keep top N.
    [~, ord]  = sort([BestSols(best_idx).E]);
    best_idx  = best_idx(ord);
    N_keep    = min(limits.(t), numel(best_idx));
    keep(best_idx(1:N_keep)) = true;
end

BestSols = BestSols(keep);
[~, ord] = sort([BestSols.SG]);
BestSols = BestSols(ord);

fprintf('\ntrim_by_type: %d solution(s) retained.\n', numel(BestSols));
for k = 1:numel(BestSols)
    fprintf('  #%-3d SG %4d  (%s)  E=%+.8e\n', k, BestSols(k).SG, ...
            sg_crystal_type(BestSols(k).SG), BestSols(k).E);
end

end

function t = sg_crystal_type(sg)
%SG_CRYSTAL_TYPE  Map a space group number to a crystal-type string.
    if sg <= 0
        t = 'lowdim';
        return;
    end
    gi = symmetrycharacteristics(sg);
    switch gi.type
        case 'cubic',              t = 'cubic';
        case 'hex',                t = 'hex';
        case 'tri',                t = 'trig';
        case 'tetra',              t = 'tetra';
        case {'ortho', 'oblique'}, t = 'ortho';
        otherwise,                 t = 'other';
    end
end

function v = fmbopt(s, field, default)
    if isfield(s, field); v = s.(field); else; v = default; end
end

function flat = flatten_sgsols(SGSols_struct)
%FLATTEN_SGSOLS  Flatten the per-type RefineSDSols output to a flat array.
%   Each element has .SG, .x, .parameters, .E, .nF — compatible with
%   VerifyStartingProfiles and ReduceToCanonical.
%   Starts as a properly-typed empty struct (not a bare []): if nothing
%   survives Newton refinement in any crystal type, this must still be a
%   struct with an 'SG' field so downstream isempty()/isfield() checks and
%   [X.SG]-style comma-list expansion work instead of erroring.
    flat = struct('SG', {}, 'x', {}, 'parameters', {}, 'E', {}, 'nF', {});
    n    = 0;
    types = fieldnames(SGSols_struct);
    for ti = 1:length(types)
        arr = SGSols_struct.(types{ti});
        if isempty(arr), continue; end
        for k = 1:length(arr)
            for j = 1:length(arr(k).Sols)
                n = n + 1;
                flat(n).SG         = arr(k).SG;              %#ok<AGROW>
                flat(n).x          = arr(k).Sols(j).x;       %#ok<AGROW>
                flat(n).parameters = arr(k).Sols(j).parameters; %#ok<AGROW>
                flat(n).E          = arr(k).Sols(j).E;        %#ok<AGROW>
                flat(n).nF         = arr(k).Sols(j).nF;       %#ok<AGROW>
            end
        end
    end
end

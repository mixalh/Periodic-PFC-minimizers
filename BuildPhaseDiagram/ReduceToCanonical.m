function BestSols = ReduceToCanonical(SGSols_struct, opts)
%REDUCETOCANONICAL  Extract canonical representatives from RefineSDSols output.
%
%   BESTSOLS = REDUCETOCANONICAL(SGSOLS_STRUCT) takes a struct whose fields
%   are crystal-type outputs from FindMinByType (each field is a struct array
%   returned by RefineSDSols), groups all solutions by (kappa, energy) across
%   every type and space group, then selects one canonical representative per
%   distinct crystal structure using the hierarchy:
%
%     1. Lowest physical dimension  (dim 1 < 2 < 3)
%     2. Highest group order        (within same dim)
%     3. Fewest active Fourier modes |b_i| > BThresh (tiebreaker)
%
%   The output BESTSOLS is a struct array compatible with BuildStartingBranches:
%     .SG          canonical space group number
%     .x           solution struct (.b, .kappa)
%     .parameters  parameters struct at solution
%     .E           energy
%
%   OPTIONS (all optional, pass as struct)
%     KapTol   max relative kappa-component difference for match  [1e-4]
%     ETolRel  max relative energy difference for match           [1e-3]
%               Needs to be loose: a subgroup representation has more
%               degrees of freedom than its parent group, so Newton can
%               reach a marginally lower energy for the same physical
%               pattern.  Kappa is the reliable discriminant; energy
%               within a kappa group is only used to avoid merging
%               genuinely distinct patterns on the same lattice.
%     BThresh  active-mode amplitude threshold                    [1e-10]
%     Verbose  print progress                                     [true]
%
%   EXAMPLE
%     [~, SGSols] = FindMinByType(alpha, m);
%     BestSols    = ReduceToCanonical(SGSols);
%     save('RefinedSols.mat', 'BestSols');   % ready for BuildStartingBranches
%
%   See also FINDMINBYTYPE, REFINESDSOLS, SYMMETRYCHARACTERISTICS.

if nargin < 2 || isempty(opts), opts = struct(); end
KapTol   = rfopt(opts, 'KapTol',   1e-4);
ETolRel  = rfopt(opts, 'ETolRel',  1e-2);
ETolExact = rfopt(opts, 'ETolExact', 1e-6);
BThresh  = rfopt(opts, 'BThresh',  1e-10);
Verbose  = rfopt(opts, 'Verbose',  true);

% =========================================================================
%  Flatten all solutions into a single list
%  Accept either a nested per-type SGSols struct (from FindMinByType) or
%  a flat array already produced by VerifyStartingProfiles.
% =========================================================================
if isfield(SGSols_struct, 'SG')
    % Already a flat array (e.g. output of VerifyStartingProfiles).
    FlatSols = SGSols_struct;
    nFlat    = numel(FlatSols);
    nTypes   = 1;
else
    % Nested per-type struct from FindMinByType / RefineSDSols.
    FlatSols = [];
    nFlat    = 0;
    types    = fieldnames(SGSols_struct);
    nTypes   = length(types);
    for ti = 1:nTypes
        t   = types{ti};
        arr = SGSols_struct.(t);
        if isempty(arr), continue; end
        for k = 1:length(arr)
            sg   = arr(k).SG;
            sols = arr(k).Sols;
            for j = 1:length(sols)
                nFlat = nFlat + 1;
                FlatSols(nFlat).SG         = sg;                    %#ok<AGROW>
                FlatSols(nFlat).x          = sols(j).x;             %#ok<AGROW>
                FlatSols(nFlat).parameters = sols(j).parameters;    %#ok<AGROW>
                FlatSols(nFlat).E          = sols(j).E;             %#ok<AGROW>
                FlatSols(nFlat).nF         = sols(j).nF;            %#ok<AGROW>
            end
        end
    end
end

if Verbose
    fprintf('ReduceToCanonical: %d total solutions across %d crystal types.\n', ...
            nFlat, nTypes);
end

if nFlat == 0
    % A properly-typed empty struct, not a bare [] -- callers (and
    % FindMinByType's must-have-SG fallback logic) do [BestSols.SG] etc. on
    % this, which errors on a bare double but works fine on an empty struct.
    BestSols = struct('SG', {}, 'x', {}, 'parameters', {}, 'E', {});
    return;
end

% =========================================================================
%  Build kappa fingerprints (sorted kappa components, zero-padded to maxJ)
% =========================================================================
maxJ = 0;
for i = 1:nFlat
    maxJ = max(maxJ, length(FlatSols(i).x.kappa));
end

kappaFP = zeros(nFlat, maxJ);
for i = 1:nFlat
    kv = sort(FlatSols(i).x.kappa(:)');
    kappaFP(i, 1:length(kv)) = kv;
end
Evec = [FlatSols.E]';

% =========================================================================
%  Greedy grouping by (kappa, energy)
% =========================================================================
assigned = false(nFlat, 1);
BestSols = [];
nBest    = 0;

for i = 1:nFlat
    if assigned(i), continue; end

    kapi = kappaFP(i,:);
    Ei   = Evec(i);

    % Find all unassigned solutions matching solution i in both kappa and E.
    match = ~assigned;
    for i2 = find(match)'
        kapDiff = max(abs(kappaFP(i2,:) - kapi)) / max(max(abs(kapi)), 1e-14);
        eDiff   = abs(Evec(i2) - Ei) / max(abs(Ei), 1e-14);
        if kapDiff >= KapTol || eDiff >= ETolRel
            match(i2) = false;
        end
    end

    group           = find(match);
    assigned(group) = true;

    best  = pick_canonical(FlatSols(group), BThresh);

    nBest = nBest + 1;
    BestSols(nBest).SG         = best.SG;          %#ok<AGROW>
    BestSols(nBest).x          = best.x;           %#ok<AGROW>
    BestSols(nBest).parameters = best.parameters;  %#ok<AGROW>
    BestSols(nBest).E          = best.E;           %#ok<AGROW>
end

% Sort by ascending energy.
[~, ord] = sort([BestSols.E]);
BestSols = BestSols(ord);

% =========================================================================
%  Second pass: energy-only deduplication
%  The kappa+energy grouping above cannot merge solutions from space groups
%  with incompatible kappa parametrisations (different J).  A second pass
%  on the already-reduced set catches these using energy alone.  The same
%  pick_canonical hierarchy (lowest dim → highest group order) chooses the
%  representative, so the most physically appropriate SG is kept.
% =========================================================================
if nBest > 1
    Evec2     = [BestSols.E]';
    assigned2 = false(nBest, 1);
    nMerged   = 0;

    for i = 1:nBest
        if assigned2(i), continue; end
        Ei     = Evec2(i);
        match2 = ~assigned2;
        for i2 = find(match2)'
            if abs(Evec2(i2) - Ei) / max(abs(Ei), 1e-30) >= ETolExact
                match2(i2) = false;
            end
        end
        grp2            = find(match2);
        assigned2(grp2) = true;
        best2   = pick_canonical(BestSols(grp2), BThresh);
        nMerged = nMerged + 1;
        Merged(nMerged) = best2;  %#ok<AGROW,NASGU>
    end

    if nMerged < nBest && Verbose
        fprintf('Energy-only pass merged %d duplicate(s).\n', nBest - nMerged);
    end
    BestSols = Merged;
    [~, ord] = sort([BestSols.E]);
    BestSols = BestSols(ord);
end

if Verbose
    fprintf('\n=== %d distinct crystal structure(s) ===\n', numel(BestSols));
    for k = 1:numel(BestSols)
        gi = symmetrycharacteristics(BestSols(k).SG);
        fprintf('  #%-3d SG %4d  (dim=%d, order=%4d)  E=%+.8e  kappa=[%s]\n', ...
                k, BestSols(k).SG, gi.dim, gi.order, BestSols(k).E, ...
                num2str(BestSols(k).x.kappa(:)', '%.5f '));
    end
end

end % ReduceToCanonical

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function best = pick_canonical(group, BThresh)
%PICK_CANONICAL  Choose the canonical representative from a group of
%  solutions that all share the same (kappa, energy).
%
%  Hierarchy:
%    1. Lowest physical dimension  (dim from symmetrycharacteristics)
%    2. Highest group order        (order from symmetrycharacteristics)
%    3. Fewest active modes        |b_i| > BThresh
%    4. Highest SG number          (3D: higher = more symmetric, e.g. 229 > 228;
%                                   2D: more negative = more symmetric)

    N    = numel(group);
    dims = zeros(1, N);
    ords = zeros(1, N);
    nmds = zeros(1, N);
    SGns = zeros(1, N);

    for i = 1:N
        gi      = symmetrycharacteristics(group(i).SG);
        dims(i) = gi.dim;
        ords(i) = gi.order;
        nmds(i) = sum(abs(group(i).x.b) > BThresh);
        SGns(i) = group(i).SG;
    end

    % Step 1: keep only lowest-dim members.
    mask = true(1, N);
    mask = mask & (dims == min(dims));

    % Step 2: among those, keep only highest-order members.
    candidates = find(mask);
    maxOrd     = max(ords(candidates));
    mask(candidates(ords(candidates) < maxOrd)) = false;

    % Step 3: among those, prefer highest SG number (3D: higher = more
    % symmetric, e.g. 229 = Im-3m over 228 = Fd-3c; 2D: more negative).
    candidates = find(mask);
    if ~isempty(candidates)
        if all(SGns(candidates) > 0)
            best_sg = max(SGns(candidates));
            mask(candidates(SGns(candidates) < best_sg)) = false;
        else
            best_sg = min(SGns(candidates));
            mask(candidates(SGns(candidates) > best_sg)) = false;
        end
    end

    % Step 4: among those, keep only fewest-active-mode members.
    candidates = find(mask);
    minModes   = min(nmds(candidates));
    mask(candidates(nmds(candidates) > minModes)) = false;

    % Take the first survivor.
    best = group(find(mask, 1));
end

function v = rfopt(s, field, default)
    if isfield(s, field); v = s.(field); else; v = default; end
end

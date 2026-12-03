function SGSols = RefineSDSols(Sols, opts)
%REFINESDSOLS  Newton-refine FindMinSD output, deduplicate, and group by SG.
%
%   SGSSOLS = REFINESDSOLS(SOLS) takes the raw struct array from FINDMINSD,
%   refines each entry with COMPUTEZEROFREEZE (fixed-domain Newton then
%   variable-domain Newton), discards non-converged and duplicate solutions,
%   and returns a struct array split by space group.
%
%   INPUT
%     SOLS    - struct array from FindMinSD, each element with fields:
%                 .x          solution (.b, .kappa) from steepest descent
%                 .parameters parameters struct (fixeddomain=true, kappa set)
%                 .E          steepest-descent energy
%                 .SG         space group number
%
%   OUTPUT
%     SGSSOLS - struct array, one element per SG that produced survivors,
%               sorted by the minimum energy within each SG:
%                 .SG    space group number
%                 .Sols  struct array sorted by ascending energy, fields:
%                          .x           solution (.b, .kappa)
%                          .parameters  parameters at solution
%                          .E           energy
%                          .nF          ||F(x)|| at solution
%
%   OPTIONS (all optional, pass as struct)
%     ETol      discard if E > ETol after Newton         [-1e-8]
%               (trivial solution has E=0, so this rejects non-negative)
%     FTol      discard if ||F|| > FTol (Newton failed)  [1e-10]
%     ETolDup   relative energy tolerance for duplicates [1e-6]
%     Verbose   print progress                           [true]
%
%   EXAMPLE
%     alpha = 1e-3;  m = sqrt(2*alpha)/3 * 0.5;
%     Sols    = FindMinSD(alpha, m);
%     SGSols  = RefineSDSols(Sols);
%     % access BCC (SG 229) solutions:
%     k = find([SGSols.SG] == 229);
%     xBCC = SGSols(k).Sols(1).x;
%
%   See also FINDMINSD, COMPUTEZEROFREEZE, DETERMINEE, DETERMINEF.

if nargin < 2 || isempty(opts), opts = struct(); end
ETol    = rfopt(opts, 'ETol',    -1e-8);
FTol    = rfopt(opts, 'FTol',    1e-10);
RCTol   = rfopt(opts, 'RCTol',   1e-12);   % rcond threshold: reject near-singular Jacobians
ETolDup = rfopt(opts, 'ETolDup', 1e-6);
Verbose = rfopt(opts, 'Verbose', true);

if isempty(Sols)
    SGSols = [];
    if Verbose, fprintf('RefineSDSols: empty input.\n'); end
    return;
end

N = numel(Sols);
if Verbose
    fprintf('RefineSDSols: refining %d candidate(s)...\n', N);
end

% =========================================================================
%  Newton refinement
% =========================================================================
refined    = [];
nRefined   = 0;

for i = 1:N
    x   = Sols(i).x;
    par = Sols(i).parameters;
    SG  = Sols(i).SG;

    try
        [xN, parN] = computezeroFreeze(x, par);
    catch ME
        if Verbose
            fprintf('  [%d/%d] SG %4d: computezeroFreeze failed (%s). Skipping.\n', ...
                    i, N, SG, ME.message);
        end
        continue;
    end

    E = determineE(xN, parN);
    F = determineF(xN, parN);
    nF = norm(F);

    % Check Jacobian conditioning: a near-singular DF means the solution is
    % degenerate (e.g. a lower-dimensional pattern with zero eigenvalue in
    % unused mode directions).  These pass the |F| test but cause Newton to
    % fail in downstream continuation.
    [~, DF] = determineDF(xN, parN);
    rc = rcond(DF);

    % Discard if Newton did not converge to a nontrivial negative-energy solution,
    % or if the Jacobian is near-singular.
    if ~isfinite(E) || E > ETol || nF > FTol || rc < RCTol
        if Verbose
            fprintf('  [%d/%d] SG %4d: rejected  E=%+.3e  |F|=%.2e  rcond=%.2e\n', ...
                    i, N, SG, E, nF, rc);
        end
        continue;
    end

    nRefined = nRefined + 1;
    refined(nRefined).x          = xN;   %#ok<AGROW>
    refined(nRefined).parameters = parN; %#ok<AGROW>
    refined(nRefined).E          = E;    %#ok<AGROW>
    refined(nRefined).SG         = SG;   %#ok<AGROW>
    refined(nRefined).nF         = nF;   %#ok<AGROW>
    refined(nRefined).rcond      = rc;   %#ok<AGROW>
end

if Verbose
    fprintf('  %d/%d survived Newton.\n', nRefined, N);
end

if nRefined == 0
    SGSols = [];
    if Verbose, fprintf('No solutions survived Newton refinement.\n'); end
    return;
end

% =========================================================================
%  Split by SG, deduplicate within each SG, sort
% =========================================================================
SGlist = unique([refined.SG]);
SGSols = [];
nSG    = 0;

for k = 1:length(SGlist)
    sg   = SGlist(k);
    mask = [refined.SG] == sg;
    grp  = refined(mask);

    % Sort by energy.
    [~, ord] = sort([grp.E]);
    grp = grp(ord);

    % Remove within-SG duplicates: two solutions are the same if their
    % energies agree to within ETolDup (relative).  After Newton, energies
    % are accurate to machine precision so this tolerance only fires when
    % two restarts converged to genuinely the same minimiser.
    grp = dedup_energy(grp, ETolDup);

    if isempty(grp), continue; end

    nSG = nSG + 1;
    SGSols(nSG).SG   = sg;   %#ok<AGROW>
    SGSols(nSG).Sols = grp;  %#ok<AGROW>
end

% Sort SGSols by the minimum energy within each SG.
if ~isempty(SGSols)
    minE = arrayfun(@(s) s.Sols(1).E, SGSols);   % Sols already sorted asc.
    [~, ord] = sort(minE);
    SGSols = SGSols(ord);
end

% =========================================================================
%  Summary
% =========================================================================
if Verbose
    fprintf('\n=== %d SG(s) with refined solutions ===\n', length(SGSols));
    for k = 1:length(SGSols)
        sg   = SGSols(k).SG;
        sols = SGSols(k).Sols;
        fprintf('  SG %4d : %d solution(s)\n', sg, length(sols));
        for j = 1:length(sols)
            fprintf('    #%d  E=%+.8e  |F|=%.2e  rcond=%.2e  |b|=%.4e  |kappa|=%.4f\n', ...
                    j, sols(j).E, sols(j).nF, sols(j).rcond, norm(sols(j).x.b), ...
                    norm(sols(j).x.kappa));
        end
    end
end

end % RefineSDSols

% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function Sols = dedup_energy(Sols, tol)
%DEDUP_ENERGY  Remove solutions with nearly identical energies.
    if numel(Sols) < 2, return; end
    Es   = [Sols.E];
    keep = true(1, numel(Sols));
    for i = 1:numel(Sols)
        if ~keep(i), continue; end
        for j = i+1:numel(Sols)
            if ~keep(j), continue; end
            rel = abs(Es(i) - Es(j)) / max(abs(Es(i)), 1e-14);
            if rel < tol
                keep(j) = false;
            end
        end
    end
    Sols = Sols(keep);
end

function v = rfopt(s, field, default)
    if isfield(s, field); v = s.(field); else; v = default; end
end

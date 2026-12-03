function F = ProveCrossingsBatch(Sites, OutFile, Opts)
%PROVECROSSINGSBATCH  Run PROVECROSSING.M at every phase-boundary point in
%   SITES (PROOFSITES.MAT, from BUILDPROOFSITES.M) in the background, one
%   PARFEVAL per boundary point on the current pool, appending each result
%   to OUTFILE as it finishes. Each point is two tasks, one per side of
%   the boundary (PROVECROSSING.M with Opts.Side = +1 / -1), so the two
%   sides of a slow 3D point run on different workers. Combine the sides
%   with SUMMARIZECROSSINGS.M.
%
%   F = PROVECROSSINGSBATCH(SITES, OUTFILE, OPTS) returns the futures.
%   The per-SG sites are grouped into one point per (curve, idx), holding
%   both patterns of the pair (the uniform state, SG -99, has no site).
%   Points are submitted largest first (most Fourier coefficients), so the
%   slowest 3D proofs start early.
%   OUTFILE holds Results (PROVECROSSING.M rows, one side each) and Points;
%   '<OutFile>.log' gets one line per finished side; '<OutFile>.done' is
%   written at the end.
%   OPTS is passed to PROVECROSSING.M (e.g. .proveOpts.UseIntval = true).
%
%   See also PROVECROSSING, PROVESITESBATCH, BUILDPROOFSITES.

if nargin < 3, Opts = struct(); end
Points = CrossingPointsFromSites(Sites);
cost = arrayfun(@(p) local_size(p.xa) + local_size(p.xb), Points);
[~, ord] = sort(cost, 'descend');
Points = Points(ord);

[d, n] = fileparts(OutFile);
logFile  = fullfile(d, [n '.log']);
doneFile = fullfile(d, [n '.done']);
if isfile(doneFile), delete(doneFile); end
Results = struct([]); %#ok<NASGU>
save(OutFile, 'Results', 'Points');
fid = fopen(logFile, 'w');
fprintf(fid, '%s  started %d boundary points (%d side tasks)\n', datestr(now, 'HH:MM:SS'), numel(Points), 2*numel(Points)); %#ok<TNOW1,DATST>
fclose(fid);

p = gcp;
F = parallel.FevalFuture.empty;
for k = 1:numel(Points)
    for s = [+1, -1]
        o = Opts;
        o.Side = s;
        F(end+1) = parfeval(p, @ProveCrossing, 1, Points(k), o); %#ok<AGROW>
    end
end
afterEach(F, @(fut) local_save(fut, OutFile, logFile), 0, 'PassFuture', true);
afterAll(F, @(~) local_done(doneFile, logFile), 0, 'PassFuture', true);
end

function s = local_size(x)
if isempty(x), s = 0; else, s = numel(x.b); end
end

function local_save(fut, OutFile, logFile)
if ~isempty(fut.Error)
    msg = sprintf('ERROR %s', fut.Error.message);
    C = [];
else
    C = fetchOutputs(fut);
    side = NaN; sgn = NaN; h = NaN; D = [NaN NaN]; mo = [NaN NaN]; rE = NaN;
    if ~isempty(C.Sides)
        S1 = C.Sides(1);
        side = S1.sign_side; sgn = S1.sign; h = S1.h; D = [S1.Dlo, S1.Dhi];
        mo = [S1.A.index, S1.B.index];
        rE = max([S1.A.rE, S1.B.rE]);
    end
    msg = sprintf('a %.4f m %.4f SG %4d/%4d side %+d: %-13s sign %+d  D [%.2e, %.2e]  h %.1e  maxrE %.1e  Morse %g %g  %.0fs %s', ...
        C.alpha0, C.m0, C.pair(1), C.pair(2), side, C.status, sgn, D, h, rE, mo, C.time, C.msg);
end
S = load(OutFile);
if ~isempty(C)
    if isempty(S.Results)
        S.Results = C;
    else
        S.Results(end+1) = C;
    end
end
save(OutFile, '-struct', 'S');
fid = fopen(logFile, 'a');
fprintf(fid, '%s  %s\n', datestr(now, 'HH:MM:SS'), msg); %#ok<TNOW1,DATST>
fclose(fid);
end

function local_done(doneFile, logFile)
fid = fopen(logFile, 'a');
fprintf(fid, '%s  all done\n', datestr(now, 'HH:MM:SS')); %#ok<TNOW1,DATST>
fclose(fid);
fid = fopen(doneFile, 'w'); fclose(fid);
end

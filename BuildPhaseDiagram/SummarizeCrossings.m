function [T, Pts] = SummarizeCrossings(OutFile)
%SUMMARIZECROSSINGS  Combine the per-side results of PROVECROSSINGSBATCH.M
%   into one verdict per boundary point (COMBINECROSSINGSIDES.M) and print
%   the tally.
%
%   [T, PTS] = SUMMARIZECROSSINGS(OUTFILE)
%   T   - table, one row per boundary point: alpha0, m0, SGA, SGB, kind,
%         curve, idx, status, hPlus, hMinus, MorseA (max over sides),
%         MorseB, maxrE, time (sum over sides). Points with a side not yet
%         finished have status 'pending'.
%   PTS - struct array of the combined results (C with both Sides).
%
%   See also PROVECROSSINGSBATCH, PROVECROSSING, COMBINECROSSINGSIDES.

if nargin < 1
    OutFile = fullfile(fileparts(mfilename('fullpath')), 'ProofResults_Crossings.mat');
end
S = load(OutFile);
R = S.Results;
P = S.Points;
Pts = struct('alpha0', {}, 'm0', {}, 'pair', {}, 'kind', {}, 'curve', {}, 'idx', {}, ...
    'Sides', {}, 'status', {}, 'time', {});
rows = cell(numel(P), 14);
for k = 1:numel(P)
    if isempty(R)
        j = [];
    else
        j = find([R.curve] == P(k).curve & [R.idx] == P(k).idx);
    end
    sides = [];
    for jj = j
        if ~isempty(R(jj).Sides)
            if isempty(sides), sides = R(jj).Sides(1); else, sides(end+1) = R(jj).Sides(1); end %#ok<AGROW>
        end
    end
    err = any(strcmp({R(j).status}, 'error'));
    if err
        status = 'error';
    elseif numel(sides) < 2
        status = 'pending';
    else
        [~, o] = sort([sides.sign_side], 'descend');
        sides = sides(o);
        status = CombineCrossingSides(sides(1), sides(2));
    end
    Pts(k) = struct('alpha0', P(k).alpha0, 'm0', P(k).m0, 'pair', P(k).pair, 'kind', P(k).kind, ...
        'curve', P(k).curve, 'idx', P(k).idx, 'Sides', sides, 'status', status, ...
        'time', sum([R(j).time]));
    hP = NaN; hM = NaN; moA = NaN; moB = NaN; rE = NaN;
    if ~isempty(sides)
        hs = [sides.h]; ss = [sides.sign_side];
        if any(ss > 0), hP = hs(find(ss > 0, 1)); end
        if any(ss < 0), hM = hs(find(ss < 0, 1)); end
        A = [sides.A]; B = [sides.B];
        moA = max([A.index]); moB = max([B.index]);
        rE = max([A.rE, B.rE]);
    end
    rows(k, :) = {P(k).alpha0, P(k).m0, P(k).pair(1), P(k).pair(2), P(k).kind, ...
        P(k).curve, P(k).idx, status, hP, hM, moA, moB, rE, Pts(k).time};
end
T = cell2table(rows, 'VariableNames', {'alpha0', 'm0', 'SGA', 'SGB', 'kind', 'curve', 'idx', ...
    'status', 'hPlus', 'hMinus', 'MorseA', 'MorseB', 'maxrE', 'time'});
[u, ~, g] = unique(T.status);
fprintf('%d boundary points:\n', height(T));
for i = 1:numel(u)
    fprintf('  %-15s %4d\n', u{i}, nnz(g == i));
end
end

function Points = CrossingPointsFromSites(Sites)
%CROSSINGPOINTSFROMSITES  Group the per-SG proof sites of BUILDPROOFSITES.M
%   into one boundary point per (curve, idx), holding both patterns of the
%   curve's pair: Points(k) has alpha0, m0, pair [SGA SGB], kind, curve,
%   idx, xa, pa, xb, pb. A uniform side (SG -99) has empty x / parameters.
%
%   See also PROVECROSSING, PROVECROSSINGSBATCH, BUILDPROOFSITES.

key = [[Sites.curve]', [Sites.idx]'];
[~, first, grp] = unique(key, 'rows', 'stable');
Points = struct('alpha0', {}, 'm0', {}, 'pair', {}, 'kind', {}, 'curve', {}, ...
    'idx', {}, 'xa', {}, 'pa', {}, 'xb', {}, 'pb', {});
for g = 1:numel(first)
    S = Sites(grp == g);
    s0 = S(1);
    P = struct('alpha0', s0.alpha, 'm0', s0.m, 'pair', s0.pair, 'kind', s0.kind, ...
        'curve', s0.curve, 'idx', s0.idx, 'xa', [], 'pa', [], 'xb', [], 'pb', []);
    for q = 1:2
        j = find([S.SG] == s0.pair(q), 1);
        if s0.pair(q) == -99 || isempty(j)
            continue;
        end
        if q == 1
            P.xa = S(j).x; P.pa = S(j).parameters;
        else
            P.xb = S(j).x; P.pb = S(j).parameters;
        end
    end
    ok = (s0.pair(1) == -99 || ~isempty(P.xa)) && (s0.pair(2) == -99 || ~isempty(P.xb));
    if ok
        Points(end+1) = P; %#ok<AGROW>
    end
end
end

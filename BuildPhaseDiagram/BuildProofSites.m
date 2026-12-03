% BuildProofSites.m
%
% Where the rigorous proofs (CHECKSOL via PROVESOLUTION.M) run to certify
% the PHASE BOUNDARIES of the filled phase diagram (PLOTFILLEDPHASEDIAGRAM.M):
% the equal-energy curves in CoexistenceCurves.mat, restricted to the
% stretches actually drawn (FILTERCURVETOMINIMAL.M -- where the pair is the
% global minimum).
%   - boundary sites:   points along each drawn stretch, about every
%                       Spacing in (m, alpha) arc length;
%   - triple/end sites: the two ends of each drawn stretch (triple points
%                       or where the boundary meets the uniform edge).
% At each point, each ordered phase of the pair (SG1, SG2) is a site; the
% warm start is the curve's own stored solution there (AllXa / AllXb with
% ParamsTemplateA / B) and its energy reference the curve's AllE. The
% uniform phase (SG -99) needs no proof: its energy is analytic.
%
% OUTPUT  ProofSites.mat (Sites: alpha, m, SG, kind, pair, curve, idx, x,
%         parameters, Eref). Prove them with PROVESITESBATCH.M; plot the
%         outcome with PLOTPROOFRESULTS.M.
%
% See also PROVESITESBATCH, PROVESITE, PLOTPROOFRESULTS,
% PLOTFILLEDPHASEDIAGRAM, PHASEBOUNDARYLINES.

clear;

Spacing  = 0.03;   % boundary sites: about every Spacing in (m, alpha) arc length
MinAlpha = 1e-3;   % alpha = 0 is the bifurcation point: nothing to prove

Surface = BuildEnergySurface();
[~, ~, ~, AllSG] = BuildPhaseDiagramRaster(Surface);
AllSGmin = unique([AllSG, -99]);
CC = load('CoexistenceCurves.mat', 'CoexistenceCurves');
Curves = CC.CoexistenceCurves;

Sites = struct('alpha', {}, 'm', {}, 'SG', {}, 'kind', {}, 'pair', {}, ...
    'curve', {}, 'idx', {}, 'x', {}, 'parameters', {}, 'Eref', {});
for i = 1:numel(Curves)
    C = Curves(i);
    [Mp, ~] = FilterCurveToMinimal(Surface, AllSGmin, C);
    if isempty(Mp)
        continue;
    end
    v = ~isnan(Mp(:)');
    d = diff([false, v, false]);
    s = find(d == 1); e = find(d == -1) - 1;
    keep = (e - s) >= 1;
    s = s(keep); e = e(keep);
    for r = 1:numel(s)
        k = s(r):e(r);
        arc = [0, cumsum(hypot(diff(C.AllM(k)), diff(C.AllAlpha(k))))];
        [~, first] = unique(floor(arc / Spacing), 'first');
        pick = unique([k(first), s(r), e(r)]);
        for p = pick
            if C.AllAlpha(p) < MinAlpha
                continue;
            end
            kind = 'boundary';
            if p == s(r) || p == e(r)
                kind = 'triple/end';
            end
            sides = {C.SG1, 'AllXa', 'ParamsTemplateA'; C.SG2, 'AllXb', 'ParamsTemplateB'};
            for q = 1:2
                if sides{q, 1} == -99
                    continue;   % uniform: analytic, nothing to prove
                end
                Sites(end+1) = struct('alpha', C.AllAlpha(p), 'm', C.AllM(p), ... %#ok<SAGROW>
                    'SG', sides{q, 1}, 'kind', kind, 'pair', [C.SG1, C.SG2], ...
                    'curve', i, 'idx', p, 'x', C.(sides{q, 2})(p), ...
                    'parameters', C.(sides{q, 3}), 'Eref', C.AllE(p));
            end
        end
    end
end
isTP = strcmp({Sites.kind}, 'triple/end');
save('ProofSites.mat', 'Sites', 'Spacing');

fprintf('Saved ProofSites.mat: %d sites (%d boundary, %d triple/end)\n', ...
    numel(Sites), nnz(~isTP), nnz(isTP));
for g = unique([Sites.SG])
    fprintf('  SG %4d: %3d sites\n', g, nnz([Sites.SG] == g));
end

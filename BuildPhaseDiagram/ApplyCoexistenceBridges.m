function [Winner, cmap, coexistence_code] = ApplyCoexistenceBridges(M, A, Winner, cmap, Bridges)
%APPLYCOEXISTENCEBRIDGES  Override BUILDPHASEDIAGRAMRASTER.M's pointwise
%   single-phase-winner raster wherever a genuine two-phase coexistence
%   window exists (FINDCOEXISTENCEBRIDGES.M -- the lower convex hull of
%   the TRUE energy, restricted to hull edges whose two endpoints come
%   from DIFFERENT SGs/the uniform state).
%
%   WHY THIS IS NEEDED: BUILDPHASEDIAGRAMRASTER.M colors each (alpha,m)
%   grid point by whichever SINGLE SG has the lowest TRUE energy exactly
%   AT that m. Inside a genuine coexistence window [m_lo,m_hi] at some
%   alpha, that is not actually the equilibrium state -- a phase-
%   separated MIXTURE of the two bounding phases has lower energy than
%   either pure phase alone there (that is exactly what the lower-hull
%   construction finds). Without this override, that whole window is
%   silently mis-colored as whichever pure phase happens to win
%   pointwise.
%
%   [WINNER, CMAP, COEXISTENCE_CODE] = APPLYCOEXISTENCEBRIDGES(M, A, WINNER, CMAP, BRIDGES)
%     M, A, WINNER, CMAP - BUILDPHASEDIAGRAMRASTER.M's own outputs
%     BRIDGES            - FINDCOEXISTENCEBRIDGES.M's output struct array
%                           (.alpha, .SG_lo, .SG_hi, .m_lo, .m_hi, .E_lo,
%                           .E_hi); each bridge's .alpha is copied
%                           directly from the same BUILDENERGYSURFACE.M
%                           slice this raster's own A(i,:) rows come from
%                           (no recomputation in between), so rows are
%                           matched by near-exact equality, not
%                           interpolation.
%
%   OUTPUT  WINNER (same size, with coexistence cells overridden to
%   COEXISTENCE_CODE), CMAP (one row appended -- a dark charcoal,
%   distinct from BUILDPHASEDIAGRAMRASTER.M's near-white "Uniform" code),
%   COEXISTENCE_CODE (= size(CMAP,1) after appending, i.e. the new row's
%   own index -- add 'Coexistence' at this position in any legend built
%   from CMAP).
%
%   See also FINDCOEXISTENCEBRIDGES, BUILDPHASEDIAGRAMRASTER,
%   PLOTFILLEDPHASEDIAGRAM, PLOTFILLEDPHASEDIAGRAMLB.

coexistence_code = size(cmap, 1) + 1;
cmap(coexistence_code, :) = [0.15, 0.15, 0.15];   % dark charcoal

if isempty(Bridges)
    return;
end

BridgeAlpha = [Bridges.alpha];
nAlpha = size(M, 1);

for i = 1:nAlpha
    a_i = A(i, 1);
    match = abs(BridgeAlpha - a_i) < 1e-10 * max(1, abs(a_i));
    if ~any(match)
        continue;
    end
    m_row = M(i, :);
    for kk = find(match)
        inwin = (m_row >= Bridges(kk).m_lo) & (m_row <= Bridges(kk).m_hi);
        Winner(i, inwin) = coexistence_code;
    end
end

end

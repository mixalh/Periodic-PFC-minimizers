function [Mplot, Aplot, Minimal] = FilterCurveToMinimal(Surface, AllSG, C)
%FILTERCURVETOMINIMAL  NaN-mask a traced equi-energy curve (one
%   CoexistenceCurves entry) down to the stretches that are a GENUINE
%   phase-diagram boundary point: both negative energy AND the actual
%   global minimum over every computed SG (ISCURVEPOINTGLOBALLYMINIMAL.M
%   -- same filter PLOTEQUIENERGYVSINTERSECTIONS.M already applies).
%   Factored out of PLOTFILLEDPHASEDIAGRAM.M so PLOTFILLEDPHASEDIAGRAMLB.M
%   (or anything else overlaying these curves) gets the identical,
%   already-tested filtering logic rather than a second copy of it.
%
%   Without this, a point where SG1/SG2 are tied but some third SG
%   already won underneath them (or, for the "fixed energy" curves, a
%   stretch traced well past where that phase stopped being the minimum
%   at all) draws a spurious line cutting through an already-colored
%   region.
%
%   [MPLOT, APLOT, MINIMAL] = FILTERCURVETOMINIMAL(SURFACE, ALLSG, C)
%     SURFACE - BUILDENERGYSURFACE.M's output
%     ALLSG   - every SG id to compare against, INCLUDING -99 (the
%               uniform state) -- e.g. UNIQUE([Surface.SG, -99]), NOT
%               BUILDPHASEDIAGRAMRASTER.M's own ALLSG output as-is (that
%               one deliberately omits -99, see its own header)
%     C       - one CoexistenceCurves entry (TRACECOEXISTENCECURVE.M
%               output); returns empty MPLOT/APLOT (both all-NaN) if
%               ~C.LandOK or C.AllAlpha is empty
%     MPLOT, APLOT - C.AllM/C.AllAlpha with every non-surviving point
%               replaced by NaN (so PLOT breaks the line there instead of
%               drawing a spurious segment across the gap)
%     MINIMAL - logical, same size as C.AllAlpha: true wherever
%               ISCURVEPOINTGLOBALLYMINIMAL.M held (regardless of the
%               separate E<0 requirement folded into MPLOT/APLOT)
%
%   See also ISCURVEPOINTGLOBALLYMINIMAL, BUILDPHASEDIAGRAMRASTER,
%   PLOTFILLEDPHASEDIAGRAM, PLOTFILLEDPHASEDIAGRAMLB,
%   PLOTEQUIENERGYVSINTERSECTIONS.

if ~C.LandOK || isempty(C.AllAlpha)
    Mplot = []; Aplot = []; Minimal = [];
    return;
end

Minimal = false(size(C.AllAlpha));
for p = 1:numel(C.AllAlpha)
    Minimal(p) = IsCurvePointGloballyMinimal(Surface, AllSG, ...
        C.SG1, C.SG2, C.AllAlpha(p), C.AllM(p), C.AllE(p));
end

Mplot = C.AllM;
Aplot = C.AllAlpha;
% E > 1e-10, not E >= 0: a curve against the uniform state (SG2 == -99) is
% traced AT E == 0, so its AllE is +-1e-16 round-off, and ">= 0" dropped
% about half its points at random (broken, dashed uniform-edge lines).
drop = (C.AllE > 1e-10) | ~Minimal | NearUniform(C);
Mplot(drop) = NaN;
Aplot(drop) = NaN;

end

function nu = NearUniform(C)
% Vertices where every stored pattern of the pair is (numerically) the
% uniform state: amplitude |b| < AmpTol*sqrt(alpha) (pattern amplitudes
% scale like sqrt(alpha)). There the two "patterns" tie at E ~ 1e-18 by
% round-off, not as a phase boundary: near alpha ~ 0.006, m ~ 0.0445 the
% traced -17/136, 136/-99 and 136/229 curves end in such a stretch (stored
% sigma |b| ~ 1e-3 with residual |F| ~ |b|; Newton collapses it to b = 0).
% Every genuine drawn vertex has max |b|/sqrt(alpha) >= 0.116.
AmpTol = 0.05;
nu = false(size(C.AllAlpha));
if ~isfield(C, 'AllXa') || ~isfield(C, 'AllXb')
    return;
end
for p = 1:numel(C.AllAlpha)
    amp = 0;
    if C.SG1 ~= -99 && numel(C.AllXa) >= p, amp = max(amp, norm(C.AllXa(p).b)); end
    if C.SG2 ~= -99 && numel(C.AllXb) >= p, amp = max(amp, norm(C.AllXb(p).b)); end
    nu(p) = amp < AmpTol * sqrt(C.AllAlpha(p));
end
end

function tf = IsCurvePointGloballyMinimal(Surface, AllSG, SG1, SG2, alpha_q, m_q, E_q, tol, pairTol, requireCoverage)
%ISCURVEPOINTGLOBALLYMINIMAL  True iff no OTHER computed SG beats E_Q at
%   (ALPHA_Q, M_Q) -- i.e. this point of an SG1/SG2 equi-energy curve
%   (where SG1 and SG2 are tied by construction, so both are excluded
%   from the comparison) is still on the true phase-diagram boundary,
%   rather than lying underneath some third phase that already won there
%   (see BUILDENERGYSURFACE.M/EVALENERGYSURFACEAT.M).
%
%   ALLSG is the full list of SG ids to check against (every SG that
%   appears anywhere in the energy surface, plus -99 for the uniform
%   state); TOL (default 1e-6) is the margin another SG's energy must
%   beat E_Q by before this point is rejected, to avoid flagging a tie
%   found by two different numerical routes as a loss by floating-point
%   noise.
%
%   ALSO requires the curve point to be the SAME pair of phases the energy
%   surface uses: for SG1 and SG2 themselves (uniform -99 excepted), where
%   the surface has a value it must agree with E_Q to within PAIRTOL
%   (default 1e-5; on correctly drawn curves the agreement is <= ~6e-7,
%   i.e. interpolation error). Otherwise the curve's continuation has
%   followed one phase onto a sheet the surface does not use -- e.g. a
%   post-fold sheet that EXTENDINM's masks exclude -- and the point is not
%   a boundary of the fill. Seen on the SG136/225 curve above alpha~0.72
%   (SG136 surface 1.4-2.7e-4 above the curve's SG136 solution), which
%   otherwise drew a stray line through the middle of the fcc region.
%
%   REQUIRECOVERAGE (default true): SG1 and SG2 (uniform excepted) must
%   have a surface value at the point, from at least one bracketing alpha
%   slice -- a curve is drawn only along an edge the fill itself has.
%
%   See also BUILDENERGYSURFACE, EVALENERGYSURFACEAT.

if nargin < 8 || isempty(tol)
    tol = 1e-6;
end
if nargin < 9 || isempty(pairTol)
    pairTol = 1e-5;
end
if nargin < 10 || isempty(requireCoverage)
    requireCoverage = true;
end

% REQUIRECOVERAGE (default true): SG1 and SG2 must also HAVE a surface
% value here (from either bracketing alpha slice, LOCAL_ONE_SLICE_E).
% Otherwise the curve runs where that SG's sweep never reached, so it is
% not an edge of the fill, and the pair check above can't be made. Seen:
% SG221's E=0 curve and the 221/225 curves at alpha 0.76-0.85, m ~0.62-0.65
% (SG221 sweeps stop at m ~0.45 there); 221/225 fragments beyond the
% uniform edge at alpha > 0.87; 136/225 at alpha 0.92-0.99. The idealized
% (alpha,m) = (0,0) end point that LOCAL_EXTEND_TO_ORIGIN prepends is
% exempt.
if alpha_q == 0 && m_q == 0
    requireCoverage = false;
end
tf = true;
for s = [SG1, SG2]
    if s == -99
        continue;
    end
    Es = EvalEnergySurfaceAt(Surface, s, alpha_q, m_q);
    if requireCoverage && isnan(Es)
        Es = local_one_slice_E(Surface, s, alpha_q, m_q);
        if isnan(Es)
            tf = false;
            return;
        end
    end
    if ~isnan(Es) && abs(Es - E_q) > pairTol
        tf = false;
        return;
    end
end
for i = 1:numel(AllSG)
    s = AllSG(i);
    if s == SG1 || s == SG2
        continue;
    end
    Es = EvalEnergySurfaceAt(Surface, s, alpha_q, m_q);
    if ~isnan(Es) && Es < E_q - tol
        tf = false;
        return;
    end
end

end

%% ========================================================================
function E = local_one_slice_E(Surface, SG, alpha_q, m_q)
% SG's energy at M_Q from whichever alpha slice bracketing ALPHA_Q covers
% M_Q (the nearer one if both do), NaN if neither does. EVALENERGYSURFACEAT.M needs both, so it returns NaN at a uniform
% edge whose m grows with alpha (e.g. m ~ sqrt(alpha) near the origin): the
% lower slice's data end just short of the curve point.
alphas = [Surface.alpha];
lo = find(alphas <= alpha_q, 1, 'last');
hi = find(alphas >= alpha_q, 1, 'first');
E = NaN;
ks = unique([lo, hi]);
[~, o] = sort(abs(alphas(ks) - alpha_q)); ks = ks(o);
for k = ks
    row = find(Surface(k).SG == SG, 1);
    if isempty(row), continue; end
    v = ~isnan(Surface(k).E(row, :));
    if nnz(v) >= 2
        mv = Surface(k).m(v);
        if m_q >= min(mv) && m_q <= max(mv)
            E = interp1(mv, Surface(k).E(row, v), m_q, 'linear');
            return;
        end
    end
end
end

function [YDot, singular, rc] = CoexistenceTangent(xa0, xb0, parameters_a0, parameters_b0, Ma, Ja, Mb, Jb, DIR)
%COEXISTENCETANGENT  Genuine analytic tangent of the combined coexistence
%   system (Fa=0, Fb=0, Ea=Eb) at one already-solved point (xa0,xb0),
%   factored out of TRACECOEXISTENCECURVE.M's LOCAL_FOLLOW_COEXISTENCE so
%   it can be recomputed on demand at an arbitrary stored curve point (not
%   just while actively continuing), e.g. by VERIFYCOEXISTENCECROSSING.M
%   to find the perpendicular direction for its side-probing check.
%
%   Solves the (ntot-1)x(ntot-1) block excluding the m-column for
%   d(xa,xb,alpha)/dm, falling back to excluding the alpha-column (solving
%   for d(xa,xb,m)/dalpha instead) if that first choice is more
%   ill-conditioned -- exactly TRACECOEXISTENCECURVE.M's own convention,
%   now shared instead of duplicated.
%
%   [YDOT, SINGULAR, RC] = COEXISTENCETANGENT(XA0, XB0, PARAMETERS_A0,
%   PARAMETERS_B0, MA, JA, MB, JB, DIR) returns:
%     YDOT     - unit tangent [dxa;dxb;dalpha;dm] in the DIR=+1/-1
%                direction (DIR default +1 if omitted -- the raw tangent
%                LINE is direction-less; callers that only need the
%                (dalpha,dm) sub-vector to build a perpendicular, like
%                VERIFYCOEXISTENCECROSSING.M, don't care about DIR's sign
%                and should resolve their own orientation separately).
%     SINGULAR - true if BOTH candidate linear systems are ill-conditioned
%                (rcond below 1e-10) -- i.e. the tangent itself is not
%                trustworthy here (a genuinely singular/near-singular
%                combined Jacobian, not just a poor choice of which
%                column to exclude).
%     RC       - the rcond actually used (of whichever system was chosen),
%                for diagnostics even when SINGULAR is false.
%
%   See also TRACECOEXISTENCECURVE, ANALYTICDFDALPHA, ANALYTICDFDM,
%   ANALYTICDEDALPHA, ANALYTICDEDM, DETERMINEDF_CACHED, DETERMINEF_CACHED.

if nargin < 9 || isempty(DIR)
    DIR = 1;
end

na = Ma + Ja; nb = Mb + Jb;

[~, DFa] = determineDF_Cached(xa0, parameters_a0);
[~, DFb] = determineDF_Cached(xb0, parameters_b0);
Fa_alpha = AnalyticDFDalpha(xa0, parameters_a0); Fa_m = AnalyticDFDm(xa0, parameters_a0);
Fb_alpha = AnalyticDFDalpha(xb0, parameters_b0); Fb_m = AnalyticDFDm(xb0, parameters_b0);
Fa0 = determineF_Cached(xa0, parameters_a0);
Fb0 = determineF_Cached(xb0, parameters_b0);
dEa_dalpha = AnalyticDEDalpha(xa0, parameters_a0); dEa_dm = AnalyticDEDm(xa0, parameters_a0);
dEb_dalpha = AnalyticDEDalpha(xb0, parameters_b0); dEb_dm = AnalyticDEDm(xb0, parameters_b0);

Nx_noalpha  = [DFa, zeros(na,nb), Fa_m;     zeros(nb,na), DFb, Fb_m;     Fa0', -Fb0', dEa_dm-dEb_dm];
rhs_noalpha = -[Fa_alpha; Fb_alpha; dEa_dalpha-dEb_dalpha];
Nx_nom      = [DFa, zeros(na,nb), Fa_alpha; zeros(nb,na), DFb, Fb_alpha; Fa0', -Fb0', dEa_dalpha-dEb_dalpha];
rhs_nom     = -[Fa_m; Fb_m; dEa_dm-dEb_dm];

rc_nom     = rcond(Nx_nom);
rc_noalpha = rcond(Nx_noalpha);

if rc_nom >= rc_noalpha
    v   = Nx_nom \ rhs_nom;         % d(xa,xb,alpha)/dm
    raw = [v; 1];                   % [dxa;dxb;dalpha;dm], dm=1
    rc  = rc_nom;
else
    v   = Nx_noalpha \ rhs_noalpha; % d(xa,xb,m)/dalpha
    raw = [v(1:end-1); 1; v(end)];  % [dxa;dxb;dalpha=1;dm]
    rc  = rc_noalpha;
end
YDot = DIR * raw / norm(raw);

singular = (rc_nom < 1e-10) && (rc_noalpha < 1e-10);

end

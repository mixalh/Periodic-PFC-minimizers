function [m, dm_dalpha] = m_path_fn(alpha, m_LB, C)
%M_PATH_FN  The prescribed m(alpha) path MergeUnusualSpheresIntoAlphaBranch.m's
%   hop-chain rides: m = min(m_LB, C*sqrt(alpha)), where
%   C = MarginFrac*mmax_factor/sqrt(mmax_alpha_divisor) (see that file's
%   Options -- m_cap(a) = MarginFrac*mmax_factor*sqrt(a/mmax_alpha_divisor),
%   i.e. exactly C*sqrt(a) for this C).
%
%   Returns the derivative too: dm/dalpha = 0 while m rides at the constant
%   m_LB (m_LB <= C*sqrt(alpha)), or C/(2*sqrt(alpha)) once the cap binds
%   (m_LB > C*sqrt(alpha)) -- needed by the chain rule in
%   NSOLVE_CONT_ALPHAMCAP.M to build its augmented Jacobian's last column,
%   Fs = Falpha + Fm*dm_dalpha, the TOTAL derivative of F with respect to
%   alpha along this path (not just alpha's own direct dependence).
%
%   See also NSOLVE_CONT_ALPHAMCAP, ANALYTICDFDALPHA, ANALYTICDFDM,
%   TRACESPHEREBRANCHARCLENGTH.

m_cap = C * sqrt(alpha);
if m_LB <= m_cap
    m = m_LB;
    dm_dalpha = 0;
else
    m = m_cap;
    dm_dalpha = C / (2*sqrt(alpha));
end

end

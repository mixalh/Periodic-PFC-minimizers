function Falpha = AnalyticDFDalpha(x, parameters)
%ANALYTICDFDALPHA  Analytic d/dalpha of the reduced residual F.
%
%   Companion to ANALYTICDFDM.M, same purpose: build the arclength-
%   augmented Jacobian's last column, but for continuation IN ALPHA
%   (mean m held fixed) instead of in m (alpha held fixed) -- see
%   NSOLVE_CONT_ALPHA.M.
%
%   DERIVATION
%   alpha enters F ONLY through the linear symbol's constant term:
%   PFCsymbol.m defines P0(y) = y^2-2y+1-alpha (dP0/dalpha = -1,
%   uniformly, for every Fourier mode) and P1(y) = 2y-2, which has NO
%   alpha-dependence at all. Two consequences:
%
%   1. F_b = Lambda(Dk).*c + nonl(c), where Lambda = P0(Dk) and the cubic
%      nonlinearity nonl(c) = FFT[u^3] has no explicit alpha-dependence
%      either (PFCproblemparameters.m's nonlinearity = @(y,par) y.^3, no
%      alpha term). So d(F_b)/dalpha = d(Lambda)/dalpha .* c = -c,
%      restricted to kredball and orbit-weighted exactly like F_b itself --
%      no convolution evaluation needed at all (unlike AnalyticDFDm.m,
%      which needs one), just the already-available c.
%
%   2. H_j (the domain-size equations, present whenever the domain is not
%      fixed) depends on P1(Dk), not P0 -- and P1 has no alpha-dependence,
%      so dH/dalpha = 0 identically. Physically: alpha shifts the energy
%      of every mode by the same additive constant (-alpha/2 per unit
%      |c_k|^2), which cannot change where the energy is stationary with
%      respect to the domain size.
%
%   INPUT
%     x          - solution struct (.b, .kappa)
%     parameters - standard parameters struct (problem, sizing)
%
%   OUTPUT
%     Falpha - d(augmented F)/dalpha, size (M+J) x 1 (or M x 1 if
%              fixeddomain), matching the ordering used in
%              NSOLVE_CONT_ALPHA/the b-block first, then J (always zero)
%              domain-equation rows.
%
%   See also NSOLVE_CONT_ALPHA, ANALYTICDFDM, NSOLVE_CONT_M, CONTMPA,
%   DETERMINEF, COUNTERS, REDUCEDTOFULL.

[~,~,~,~,~,~,kredball,symmetry,groupinfo] = CachedCounters(parameters.sizing, parameters.problem);
J = groupinfo.J;
orbit = groupinfo.order ./ symmetry.stabilizer;

c = reducedtofull(x.b, parameters.sizing, parameters.problem);

dFb_dalpha = -orbit(kredball) .* c(kredball);

if parameters.problem.fixeddomain
    Falpha = dFb_dalpha;
else
    Falpha = [dFb_dalpha; zeros(J,1)];
end

end

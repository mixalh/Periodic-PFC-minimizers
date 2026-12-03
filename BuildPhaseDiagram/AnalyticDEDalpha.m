function dEdalpha = AnalyticDEDalpha(x, parameters)
%ANALYTICDEDALPHA  Analytic partial derivative of the ENERGY E (not the
%   residual F) with respect to alpha, holding x (.b, .kappa) fixed.
%
%   Companion to ANALYTICDFDALPHA.M: that gives d/dalpha of the GRADIENT
%   F = grad E; this gives d/dalpha of E itself -- a different quantity,
%   needed for the energy-equality row (Ea = Eb) in the coexistence
%   continuation NSOLVE_CONT_COEXISTENCE.M. (On the solution manifold,
%   where Fa=Fb=0, the envelope theorem would make this the TOTAL
%   derivative along either branch too -- but the Newton iterate isn't
%   exactly on that manifold mid-solve, so the general/explicit partial
%   derivative is what the Jacobian needs.)
%
%   DERIVATION
%   alpha enters E only through the quadratic part E1 = (1/2)*sum_k
%   Lambda_k*c_k*c_{-k}, Lambda = P0(Delta_k) = Delta_k^2-2*Delta_k+1-alpha
%   (PFCsymbol.m), so dLambda_k/dalpha = -1 uniformly, for every k
%   including k=0 -- and, when fixedmean, the normalization subtraction
%   -Lambda_0*m^2/2 (see DETERMINEE.m). The quartic part E2 has no
%   alpha-dependence at all (same fact ANALYTICDFDALPHA.M relies on).
%
%     dE1/dalpha = -(1/2)*sum_k c_k*c_{-k}  -  d/dalpha[-Lambda_0*m^2/2]
%                = -(1/2)*S + m^2/2,
%     where S = sum(c.*cflipped,'all') over the FULL tensor (every k,
%     including k=0), c from REDUCEDTOFULL at the CURRENT
%     parameters.problem.mean.
%     dE2/dalpha = 0
%
%   Sanity check: at the uniform state (c_0=m, every other c_k=0),
%   S=m^2 and dE/dalpha = m^2/2 - m^2/2 = 0 -- consistent with E(uniform)
%   being identically 0 for every alpha (DETERMINEE.m's normalization is
%   built to guarantee exactly that, for any alpha).
%
%   Not yet cross-checked against a finite difference -- do that (extend
%   VALIDATEANALYTICDFDM.M's pattern) before trusting this in a full
%   production run.
%
%   See also ANALYTICDFDALPHA, ANALYTICDEDM, DETERMINEE, DETERMINEF,
%   NSOLVE_CONT_COEXISTENCE.

N = parameters.sizing.N;
NN = 2*N+1;
c = reducedtofull(x.b, parameters.sizing, parameters.problem);
cflipped = c(NN(1):-1:1, NN(2):-1:1, NN(3):-1:1);
S = real(sum(c.*cflipped, 'all'));

if parameters.problem.fixedmean
    m = parameters.problem.mean;
    dEdalpha = m^2/2 - 0.5*S;
else
    dEdalpha = -0.5*S;
end

end

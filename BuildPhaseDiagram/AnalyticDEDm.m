function dEdm = AnalyticDEDm(x, parameters)
%ANALYTICDEDM  Analytic partial derivative of the ENERGY E (not the
%   residual F) with respect to m, holding x (.b, .kappa) fixed.
%
%   Companion to ANALYTICDFDM.M (that gives d/dm of the GRADIENT F; this
%   gives d/dm of E itself), needed for the energy-equality row (Ea = Eb)
%   in NSOLVE_CONT_COEXISTENCE.M.
%
%   DERIVATION
%   m enters E only through c_0 = m (the fixed DC Fourier coefficient
%   REDUCEDTOFULL injects -- x.b never includes k=0 when fixedmean is
%   true, see COUNTERS.m) and, when fixedmean, through the explicit
%   normalization subtraction -Enonlinearity(m) and -Lambda_0*m^2/2 (see
%   DETERMINEE.m).
%
%   The quadratic part's m-dependence cancels EXACTLY against its own
%   normalization term (both equal Lambda_0*m, opposite sign):
%   dE1/dm = Lambda_0*m - Lambda_0*m = 0 identically.
%
%   The quartic part's dependence on c_0 (holding every OTHER c_k fixed)
%   is, by the same gradient identity DETERMINEF.m relies on (dE2/dc_k =
%   nonl_k, the k-th component of the convolution nonl =
%   convpolynomialtensor(c,nonlinearity,order,parameters), before any
%   restriction to kredball/orbit-weighting), exactly nonl's value at the
%   zero-frequency (DC) index -- obtained here the same way DETERMINEE.m
%   gets its own zero-component (ZEROCOMPONENT=true), just with
%   "nonlinearity"/order in place of "Enonlinearity"/order+1. Subtracting
%   the normalization term's own derivative, d/dm[Enonlinearity(m)] =
%   nonlinearity(m) (nonlinearity IS Enonlinearity's derivative by
%   definition -- see PFCPROBLEMPARAMETERS.m):
%
%     dE/dm = nonl_0 - nonlinearity(m)
%
%   Sanity check: at the uniform state (c_0=m, every other c_k=0),
%   u(x)=m everywhere so nonl_0 = FFT[u^3]_0 = m^3 = nonlinearity(m),
%   giving dE/dm = 0 -- consistent with E(uniform) being identically 0
%   for every m (by construction of the normalization).
%
%   Not yet cross-checked against a finite difference -- do that before
%   trusting this in a full production run.
%
%   See also ANALYTICDFDM, ANALYTICDEDALPHA, DETERMINEE, DETERMINEF,
%   CONVPOLYNOMIALTENSOR, NSOLVE_CONT_COEXISTENCE.

c = reducedtofull(x.b, parameters.sizing, parameters.problem);

nonlinearity = parameters.problem.nonlinearity;
order        = parameters.problem.ordernonlinearity;
nonl0 = real(convpolynomialtensor(c, nonlinearity, order, parameters, true));

if parameters.problem.fixedmean
    m = parameters.problem.mean;
    dEdm = nonl0 - nonlinearity(m, parameters.problem);
else
    dEdm = nonl0;
end

end

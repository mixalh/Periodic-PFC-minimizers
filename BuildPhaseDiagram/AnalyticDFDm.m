function Fm = AnalyticDFDm(x, parameters)
%ANALYTICDFDM  Analytic d/dm of the reduced residual F.
%
%   Replaces the central finite difference previously used inside
%   NSolve_Cont_M's RHS (and ContMPA's initial tangent calculation) to
%   build the arclength-augmented Jacobian's last column. That finite
%   difference cost 2 extra full nonlinear DETERMINEF evaluations on
%   every single Newton iteration; this costs one cheaper, lower-order
%   convolution call.
%
%   DERIVATION
%   m enters F only through c_0 = m, the fixed (non-unknown) mean
%   coefficient inserted by REDUCEDTOFULL. Two facts collapse dF/dm to a
%   single existing building block:
%
%   1. F is never evaluated at k=0: COUNTERS.m explicitly excludes k=0
%      from kredball whenever parameters.problem.fixedmean is true (see
%      counters.m, "remove k=0 as a variable"). Since the linear part of
%      F is diagonal in Fourier space (Lambda_k * c_k), it contributes
%      nothing to d(F_k)/dm for any k actually solved for (k ~= 0).
%
%   2. In physical space, u(x) = IFFT[c](x), and c_0 = m is exactly u's
%      spatially-constant (DC) component, so du/dm = 1 uniformly. The
%      cubic nonlinearity's contribution is nonl_k(c) = FFT[u^3]_k, so
%      d(nonl_k)/dm = FFT[3*u^2]_k = FFT[D1nonlinearity(u)]_k -- exactly
%      CONVPOLYNOMIALTENSOR(c, D1nonlinearity, ordernonlinearity-1,
%      parameters) called with its single (non-shifted) output, since no
%      shift is needed: differentiating w.r.t. c_0 is a "shift by zero"
%      in the same shift-column trick DETERMINEDF.m uses internally to
%      build its other columns (SH/OK/PFC all share this nonlinearity/
%      D1nonlinearity/ordernonlinearity=3 structure, so this holds for
%      all three problem types, not just PFC).
%
%   For the domain-size (kappa) equations H (present whenever the domain
%   is not fixed), dH/dm = 0 identically: H's only possible m-dependence
%   would come from a k=0 term weighted by Deltakj(0,:,:,j), which is
%   identically zero for every crystal type (Deltakj is always a
%   homogeneous quadratic form in the wave vector, with no constant
%   term -- see counters.m's DETERMINEDELTAKJ). Physically: a uniform
%   shift of the field doesn't change the optimal domain size.
%
%   Verified numerically against the original central finite difference
%   by VALIDATEANALYTICDFDM.M -- run that once on a representative
%   solution before trusting this in a full production run.
%
%   INPUT
%     x          - solution struct (.b, .kappa)
%     parameters - standard parameters struct (problem, sizing)
%
%   OUTPUT
%     Fm - d(augmented F)/dm, size (M+J) x 1 (or M x 1 if fixeddomain),
%          matching the ordering used in NSolve_Cont_M/ContMPA: the
%          b-block first, then J domain-equation rows (always zero).
%
%   See also NSOLVE_CONT_M, CONTMPA, DETERMINEF, DETERMINEDF,
%   CONVPOLYNOMIALTENSOR, COUNTERS, REDUCEDTOFULL.
%
%   CACHING
%   kredball/orbit (from COUNTERS, via SYMMETRYCHARACTERISTICS) depend only
%   on SG, parameters.sizing.{N,K,tau} and parameters.problem.fixedmean --
%   never on x or parameters.problem.mean. Along a single NSolve_Cont_M
%   corrector solve (and typically across many ContMPA predictor steps,
%   until CheckResize changes the tensor size) every one of those is held
%   fixed, so COUNTERS' full symmetry-ball computation was being repeated,
%   byte-for-byte identically, on every single Newton iteration -- and not
%   just here: determineF_Cached/determineDF_Cached (the versions of
%   Base/determineF.m and Base/determineDF.m used elsewhere in this same
%   Newton iteration, via NSolve_Cont_M) need the identical result. Rather
%   than keep a separate cache here, this calls CachedCounters.m, which
%   all three share -- so at most one real counters() computation happens
%   per change of (SG,fixedmean,N,K,tau), not up to three.

[~,~,~,~,~,~,kredball,symmetry,groupinfo] = CachedCounters(parameters.sizing, parameters.problem);
J = groupinfo.J;
orbit = groupinfo.order ./ symmetry.stabilizer;

c = reducedtofull(x.b, parameters.sizing, parameters.problem);

D1nonlinearity = parameters.problem.D1nonlinearity;
order          = parameters.problem.ordernonlinearity;
fv = convpolynomialtensor(c, D1nonlinearity, order-1, parameters);

dFb_dm = orbit(kredball) .* fv(kredball);

if parameters.problem.fixeddomain
    Fm = dFb_dm;
else
    Fm = [dFb_dm; zeros(J,1)];
end

end

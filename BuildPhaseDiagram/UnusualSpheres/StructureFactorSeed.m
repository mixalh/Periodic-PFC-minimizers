function [x0, info] = StructureFactorSeed(R, parameters, amp, sigma_frac)
%STRUCTUREFACTORSEED  Build a symmetry-reduced Fourier seed from a list of
%   fractional atomic coordinates (e.g. Wyckoff positions), by computing
%   the crystallographic structure factor and projecting it into the
%   space group's reduced representation.
%
%   [X0, INFO] = STRUCTUREFACTORSEED(R, PARAMETERS, AMP) returns a seed
%   x0.b whose shape directly reflects the atomic arrangement R, rather
%   than random noise or a nearby simpler phase.
%
%   [...] = STRUCTUREFACTORSEED(R, PARAMETERS, AMP, SIGMA_FRAC) uses
%   Gaussian bumps of fractional width SIGMA_FRAC instead of point atoms
%   (passed through to REDUCEDSEEDFROMSITES) -- a low-pass that keeps the
%   seed's norm off the high-|k| modes. Omit / [] for the sharp seed.
%
%   METHOD
%   The structure factor F(k) = sum_j exp(2*pi*i * k.r_j), evaluated at
%   every integer wave vector k in the current (2N+1)^3 tensor, is
%   exactly invariant under the space group's operations whenever R is a
%   genuine union of Wyckoff orbits for that group -- i.e. it is already
%   the correct symmetry-reduced Fourier representation of the crystal
%   structure, up to the same round-trip re-symmetrization FindMinSD.m's
%   own MAKE_INIT_GUESS uses to force an arbitrary raw guess into the
%   group's exact structure:
%       b_raw = fulltoreduced(F, sizing, problem);
%       c     = reducedtofull(b_raw, sizing, problem);   % forces exact symmetry
%       b0    = fulltoreduced(c, sizing, problem);
%   This round trip is a no-op (up to floating point) if R was already
%   exactly symmetric under the group; it corrects small residual
%   asymmetry otherwise (e.g. from an approximate/idealized coordinate
%   table -- see WYCKOFFCOORDINATES.m's note on the sigma-phase values).
%
%   The k=0 (mean) component is excluded, since c_0=m is fixed externally,
%   not part of b (see REDUCEDTOFULL.m; COUNTERS.m's kredball/ksymball
%   already exclude k=0 whenever fixedmean is true, so this exclusion is
%   belt-and-suspenders, not strictly required, but kept explicit for
%   clarity). The result is rescaled so its norm equals AMP (a target
%   overall amplitude -- e.g. sqrt(alpha), the typical PFC pattern
%   amplitude scale) since the raw structure factor's magnitude reflects
%   atom COUNT, not the physically appropriate PFC amplitude.
%
%   INPUTS
%     R          - Natoms x 3 matrix of fractional atomic coordinates in
%                  [0,1)^3 (see WYCKOFFCOORDINATES.m)
%     parameters - standard parameters struct (problem, sizing); only
%                  parameters.sizing (N) and parameters.problem (SG,
%                  fixedmean) are used
%     amp        - target norm(x0.b) after rescaling (e.g. sqrt(alpha))
%     sigma_frac - (optional) Gaussian bump width, scalar or [sx sy sz]
%                  as a fraction of each cell edge; [] / omitted = sharp
%                  point-atom seed (see LBBUMPSIGMAFORSG, REDUCEDSEEDFROMSITES)
%
%   OUTPUTS
%     x0   - struct with field .b (symmetry-reduced Fourier coefficients).
%            .kappa is NOT set here -- choose it separately (e.g. via
%            FINDKAPPA) and refine it via the alternating descent.
%     info - struct with .Fraw (the unprojected full structure-factor
%            tensor, for inspection/plotting) and .rawnorm (norm(b0)
%            before rescaling, so you can sanity-check the seed isn't
%            degenerate -- e.g. exactly zero, which would mean R does not
%            actually match SG's symmetry, or all its structure-factor
%            weight fell outside the current K-truncation)
%
%   See also WYCKOFFCOORDINATES, REDUCEDSEEDFROMSITES, REDUCEDTOFULL, FULLTOREDUCED.

if nargin < 4, sigma_frac = []; end
[b0, F] = ReducedSeedFromSites(R, parameters, sigma_frac);

rawnorm = norm(b0);
if rawnorm > 0
    b0 = b0 * (amp / rawnorm);
else
    warning('StructureFactorSeed:zeroSeed', ...
        ['Projected seed is exactly zero -- R may not match SG''s symmetry, ' ...
         'or all its structure-factor weight fell outside the current K-truncation.']);
end

x0.b = b0;

info.Fraw    = F;
info.rawnorm = rawnorm;

end

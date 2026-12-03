function [b0, Fraw] = ReducedSeedFromSites(R, parameters, sigma_frac)
%REDUCEDSEEDFROMSITES  Structure factor of a set of fractional coordinates,
%   projected into the space group's reduced Fourier representation, with
%   NO rescaling. Shared core of STRUCTUREFACTORSEED.m.
%
%   [B0, FRAW] = REDUCEDSEEDFROMSITES(R, PARAMETERS) returns the reduced
%   coefficients B0 (unrescaled -- caller decides target amplitude) and the
%   raw full structure-factor tensor FRAW (before projection).
%
%   [...] = REDUCEDSEEDFROMSITES(R, PARAMETERS, SIGMA_FRAC) replaces the
%   infinitely-sharp point atoms with Gaussian bumps of fractional width
%   SIGMA_FRAC (scalar, or [sx sy sz] as a fraction of each conventional-
%   cell edge -- see LBBUMPSIGMAFORSG). This multiplies the point-atom
%   structure factor by the real, positive envelope
%       exp(-2*pi^2 * (sx^2*kx^2 + sy^2*ky^2 + sz^2*kz^2))
%   over integer Fourier indices k, low-passing the seed so its norm is
%   not dominated by high-|k| modes far off the critical shell (where the
%   PFC symbol is large and plain descent from the seed blows up). A
%   0/empty SIGMA_FRAC (the default) leaves the delta-function seed
%   unchanged. The envelope is invariant under the space group's point
%   group for A15 (sx=sy=sz) and sigma (sx=sy, z distinct), so the
%   re-symmetrization below stays a near-no-op.
%
%   ADDITIVITY: the structure factor F(k) = sum_j exp(2*pi*i*k.r_j) is a
%   sum over atoms, and FULLTOREDUCED / REDUCEDTOFULL are linear maps, so
%   this function is additive over disjoint atom sets:
%       REDUCEDSEEDFROMSITES([R1;R2], p) == REDUCEDSEEDFROMSITES(R1, p)
%                                          + REDUCEDSEEDFROMSITES(R2, p)
%   (up to floating point). FINDUNUSUALSPHERESCONSTRAINED.m relies on this
%   to split a full-structure seed into a "core" sublattice contribution
%   (e.g. A15's Wyckoff 2a, which alone is a BCC lattice) and an "extra"
%   contribution from the remaining Wyckoff sites, so that the extra part
%   can be tracked/constrained separately during relaxation.
%
%   See also STRUCTUREFACTORSEED, WYCKOFFCOORDINATESSPLIT.

N  = parameters.sizing.N;
NN = 2*N+1;

[kx, ky, kz] = ndgrid(-N(1):N(1), -N(2):N(2), -N(3):N(3));

Natoms = size(R, 1);
Fraw = zeros(NN(1), NN(2), NN(3));
for j = 1:Natoms
    Fraw = Fraw + exp(2i*pi*(kx*R(j,1) + ky*R(j,2) + kz*R(j,3)));
end

% Optional Gaussian real-space bump: multiply by a low-pass envelope.
if nargin >= 3 && ~isempty(sigma_frac) && any(sigma_frac(:) > 0)
    s = sigma_frac(:).';
    if isscalar(s), s = [s, s, s]; end
    env  = exp(-2*pi^2 * (s(1)^2 * kx.^2 + s(2)^2 * ky.^2 + s(3)^2 * kz.^2));
    Fraw = Fraw .* env;
end

% Exclude k=0 (c_0=m is fixed externally, not part of b).
Fraw(N(1)+1, N(2)+1, N(3)+1) = 0;

b_raw = fulltoreduced(Fraw, parameters.sizing, parameters.problem);

% Re-symmetrize (no-op if R was already an exact union of group orbits;
% corrects small residual asymmetry otherwise).
c  = reducedtofull(b_raw, parameters.sizing, parameters.problem);
b0 = fulltoreduced(c, parameters.sizing, parameters.problem);

end

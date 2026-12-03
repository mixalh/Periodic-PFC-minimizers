function a = ProjExtra(Rextra, parameters, b)
%PROJEXTRA  Amplitude of a reduced-coefficient vector b along the
%   normalized "extra" (non-core Wyckoff sites) seed direction.
%
%   The direction is REBUILT here from Rextra at parameters.sizing.N, so it
%   stays valid even after a variable-domain solve has resized the Fourier
%   tensor (which changes the length and ordering of the reduced
%   coefficients -- a fixed e_extra vector captured at the original sizing
%   would then be the wrong length, or worse, silently misaligned).
%
%   Returns NaN if the extra seed projects to zero at this sizing, or if
%   the rebuilt direction still does not match numel(b) (should not
%   happen when parameters is the one returned alongside b).
%
%   See also REDUCEDSEEDFROMSITES, WYCKOFFCOORDINATESSPLIT,
%   FINDUNUSUALSPHERESCONSTRAINED.

e  = ReducedSeedFromSites(Rextra, parameters);
ne = norm(e);
if ne == 0 || numel(e) ~= numel(b)
    a = NaN;
    return;
end
a = real((e / ne)' * b);

end

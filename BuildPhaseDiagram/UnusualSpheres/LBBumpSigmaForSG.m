function sigma_frac = LBBumpSigmaForSG(SG)
%LBBUMPSIGMAFORSG  Gaussian bump width (as a fraction of each conventional-
%   cell edge) for the A15 / sigma LB seeds, from the compact-bump radius
%   a0 in LB_to_PFC_A15_sigma_notes.tex:
%       A15   (SG 223, cubic):       a = 2*pi*sqrt(5),              a0 = a/5.5
%       sigma (SG 136, tetragonal):  a = 2*pi*4.44, c = 2*pi*2.27,  a0 = c/6
%
%   A bump of physical radius a0 is isotropic in PHYSICAL space, hence
%   anisotropic in fractional coordinates of a non-cubic cell:
%       sigma_frac(d) = a0 / (edge length along d).
%   Passed to STRUCTUREFACTORSEED / REDUCEDSEEDFROMSITES, this puts a
%   Gaussian envelope exp(-2*pi^2 * sum_d sigma_frac(d)^2 * k_d^2) on the
%   structure factor, suppressing the high-|k| content that an
%   infinitely-sharp delta seed dumps most of its norm into (which is what
%   makes plain descent from the raw seed run away).
%
%   Returns a 1x3 row [sigma_x sigma_y sigma_z].
%
%   CAVEAT: the notes call a0 a "radius". Reading it as the Gaussian
%   standard deviation (this function) is the literal choice; reading it
%   as a compact support implies a smaller effective sigma. Callers expose
%   a scale factor on top of this value -- sweep it.
%
%   See also LBCELLSIZEFORSG, LBTARGETFORSG, REDUCEDSEEDFROMSITES,
%   STRUCTUREFACTORSEED.

switch SG
    case 223                 % A15, cubic
        a  = 2*pi*sqrt(5);
        a0 = a / 5.5;
        sigma_frac = [a0/a, a0/a, a0/a];
    case 136                 % sigma, tetragonal
        a  = 2*pi*4.44;
        c  = 2*pi*2.27;
        a0 = c / 6;
        sigma_frac = [a0/a, a0/a, a0/c];
    otherwise
        error('LBBumpSigmaForSG:unknownSG', ...
            'No LB bump radius defined for SG %d (only 223=A15, 136=sigma).', SG);
end

end

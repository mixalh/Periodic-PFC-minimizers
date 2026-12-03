function kappa0 = LBCellSizeForSG(SG)
%LBCELLSIZEFORSG  Crystallographically-motivated initial kappa (domain
%   size) for SG 223 (A15) or SG 136 (sigma), from the LB seed lattice
%   constants in LB_to_PFC_A15_sigma_notes.tex / seed_fk_pfc.m:
%       A15:   a = 2*pi*sqrt(5)              (cubic, J=1)
%       sigma: a = 2*pi*4.44, c = 2*pi*2.27  (tetragonal, J=2)
%
%   CONVERSION a (real-space domain length, one dimension) -> kappa: from
%   GRAPHICS/PLOTSOLUTION.m's own real-space grid construction (the
%   authoritative place this codebase converts kappa back to physical
%   length for plotting), scale = 2*pi./sqrt(kappa), i.e.
%       a = 2*pi/sqrt(kappa)  <=>  kappa = (2*pi/a)^2.
%   Since both notes lattice constants are already written as 2*pi*factor,
%   this simplifies to kappa = 1/factor^2. Cross-checked against
%   COUNTERS.m's knorm=sqrt(Deltakj*tau) and FINDKAPPA.m's own
%   kappa=1/(smallest nonzero integer |k|^2) -- both agree kappa scales
%   like 1/(domain size)^2, not domain size^2 (an easy sign to get
%   backwards).
%
%   These are SEEDS, not constraints (per the notes): kappa should still
%   be refined afterward (e.g. by AlternatingSteepestDescent's kappa-block
%   descent), not held fixed at this value. Previously FindUnusualSpheres
%   FromWyckoff.m/Constrained.m used FINDKAPPA.m's generic "smallest
%   nonzero mode on the critical shell" guess instead (e.g. kappa=[0.5;
%   0.5] for sigma, vs the crystallographically-correct [0.0507; 0.1941]
%   here) -- a domain far too small for a genuine 30-atom sigma motif,
%   plausibly the real driver behind the catastrophic energy blowup seen
%   in FindUnusualSpheresConstrained.m's Phase A.
%
%   See also SEED_FK_PFC, LBTARGETFORSG, LB_to_PFC_A15_sigma_notes.tex.

switch SG
    case 223
        a = 2*pi*sqrt(5);
        kappa0 = (2*pi/a)^2;         % = 1/5, cubic (J=1): single scalar
    case 136
        a = 2*pi*4.44;
        c = 2*pi*2.27;
        kappa0 = [(2*pi/a)^2; (2*pi/c)^2];   % tetragonal (J=2): [a-direction; c-direction]
    otherwise
        error('LBCellSizeForSG:unknownSG', ...
            'No LB cell size defined for SG %d (only 223=A15, 136=sigma).', SG);
end

end

function R = WyckoffCoordinates(SG)
%WYCKOFFCOORDINATES  Fractional atomic coordinates for known Frank-Kasper
%   sphere-packing structures, for use as a structure-factor-based
%   initial guess (see STRUCTUREFACTORSEED.m).
%
%   R = WYCKOFFCOORDINATES(SG) returns an N x 3 matrix of fractional
%   coordinates (each row in [0,1)^3) for the N atoms in the conventional
%   unit cell of the structure associated with space group SG.
%
%   SUPPORTED SG:
%     223 - A15 (Cr3Si / beta-W structure), Pm-3n, cubic, 8 atoms/cell
%           (Wyckoff 2a + 6c, no free internal parameters). Simple,
%           standard structure -- HIGH CONFIDENCE.
%
%     136 - sigma phase (FeCr-type Frank-Kasper), P4_2/mnm, tetragonal,
%           30 atoms/cell (Wyckoff 2a + 4f + 8i + 8i' + 8j). Uses
%           commonly-cited IDEALIZED internal parameters (x,y,z) from the
%           soft-matter/Frank-Kasper literature -- MODERATE CONFIDENCE
%           ONLY. Real sigma-phase alloys have compound-specific refined
%           parameters that differ somewhat from these idealized values.
%           If you have a specific reference/CIF you trust more, replace
%           the numbers in the SG==136 block below; nothing else in this
%           file or its callers needs to change.
%
%     194 - ideal hexagonal close-packed (HCP) spheres, P6_3/mmc, hex
%           (J=2: [a-direction; c-direction], same convention as
%           LBCELLSIZEFORSG.M's tetragonal entries), 2 atoms/cell
%           (Wyckoff 2c, no free internal parameters: (1/3,2/3,1/4) and
%           (2/3,1/3,3/4)). Simple, standard structure -- HIGH CONFIDENCE.
%           Added because this single-orbit structure is reported
%           elsewhere in the PFC literature but was never found by this
%           codebase's generic random-restart search, despite SG 194
%           being on FINDMINSD.M's "important" list alongside FCC/BCC
%           (225/229) -- see FINDHCPFROMWYCKOFF.M for the explicit-seed
%           test this enables. NOTE: unlike A15/sigma there is no
%           LB_to_PFC notes-derived cell size for this SG --
%           FINDHCPFROMWYCKOFF.M instead reuses FCC's/BCC's own
%           already-converged kappa (same primary length scale, since all
%           three are close-packings of the same linearly-unstable
%           wavelength) with the ideal c/a = sqrt(8/3) ratio imposed on
%           top of it.
%
%   All three lists were constructed to be exactly centrosymmetric
%   (checked by hand: every atom has an inversion partner at 1-r),
%   matching all three space groups being centrosymmetric -- consistent
%   with the resulting structure factor coming out purely real (see
%   STRUCTUREFACTORSEED.m).
%
%   See also STRUCTUREFACTORSEED, FINDHCPFROMWYCKOFF.

switch SG
    case 223  % A15 / Cr3Si / beta-W, Pm-3n
        R = [ ...
            0,      0,      0;
            1/2,    1/2,    1/2;
            1/4,    0,      1/2;
            3/4,    0,      1/2;
            1/2,    1/4,    0;
            1/2,    3/4,    0;
            0,      1/2,    1/4;
            0,      1/2,    3/4];

    case 136  % sigma phase, P4_2/mnm -- idealized coordinates, see note above
        % Wyckoff 2a
        R2a = [0,0,0; 1/2,1/2,1/2];

        % Wyckoff 4f, x ~ 0.400
        xf = 0.400;
        R4f = [ xf,        xf,        0;
               -xf,       -xf,        0;
                1/2-xf,    1/2+xf,    1/2;
                1/2+xf,    1/2-xf,    1/2];

        % Wyckoff 8i (first site), x ~ 0.463, y ~ 0.131
        xi1 = 0.463; yi1 = 0.131;
        R8i1 = [ xi1,       yi1,       0;
                -xi1,      -yi1,       0;
                -yi1,       xi1,       0;
                 yi1,      -xi1,       0;
                1/2-xi1,    1/2+yi1,   1/2;
                1/2+xi1,    1/2-yi1,   1/2;
                1/2+yi1,    1/2+xi1,   1/2;
                1/2-yi1,    1/2-xi1,   1/2];

        % Wyckoff 8i (second, independent site), x ~ 0.740, y ~ 0.065
        xi2 = 0.740; yi2 = 0.065;
        R8i2 = [ xi2,       yi2,       0;
                -xi2,      -yi2,       0;
                -yi2,       xi2,       0;
                 yi2,      -xi2,       0;
                1/2-xi2,    1/2+yi2,   1/2;
                1/2+xi2,    1/2-yi2,   1/2;
                1/2+yi2,    1/2+xi2,   1/2;
                1/2-yi2,    1/2-xi2,   1/2];

        % Wyckoff 8j, x ~ 0.182, z ~ 0.252
        xj = 0.182; zj = 0.252;
        R8j = [ xj,        xj,        zj;
               -xj,       -xj,        zj;
               -xj,       -xj,       -zj;
                xj,        xj,       -zj;
                1/2-xj,    1/2+xj,    1/2+zj;
                1/2+xj,    1/2-xj,    1/2+zj;
                1/2+xj,    1/2-xj,    1/2-zj;
                1/2-xj,    1/2+xj,    1/2-zj];

        R = [R2a; R4f; R8i1; R8i2; R8j];

    case 194  % ideal HCP, P6_3/mmc -- Wyckoff 2c, no free parameters
        R = [ ...
            1/3,    2/3,    1/4;
            2/3,    1/3,    3/4];

    otherwise
        error('WyckoffCoordinates: no coordinate table for SG %d (only 223=A15, 136=sigma, 194=HCP).', SG);
end

% Wrap into [0,1) for cleanliness (the structure factor is periodic in
% fractional coordinates regardless, so this step is cosmetic only).
R = mod(R, 1);

end

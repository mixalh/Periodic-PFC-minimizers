function [Rcore, Rextra, corelabel] = WyckoffCoordinatesSplit(SG)
%WYCKOFFCOORDINATESSPLIT  Split a Frank-Kasper structure's atoms (see
%   WYCKOFFCOORDINATES.m) into a "core" sublattice -- its smallest,
%   highest-symmetry Wyckoff site, which by itself reduces to a simpler,
%   already-known degenerate structure -- and the "extra" atoms that make
%   the full structure genuinely different from that core.
%
%   RATIONALE: FindUnusualSpheresFromWyckoff.m was observed to relax A15
%   (SG 223) seeds all the way to the exact BCC solution, and sigma (SG
%   136) seeds to a simpler "2D tubular" profile -- i.e. descent collapses
%   onto a degenerate sub-case of the group's own reduced representation
%   rather than the intended multi-site structure. This split isolates the
%   part of the reduced-coefficient seed responsible for that degenerate
%   sub-case (the core) from the part that is unique to the full structure
%   (the extra atoms), so FINDUNUSUALSPHERESCONSTRAINED.m can hold the
%   extra part away from zero during an initial relaxation phase and test
%   whether a genuine, distinct local minimum exists nearby before
%   accepting that it does not.
%
%   For SG 223 (A15): core = Wyckoff 2a (2 atoms/cell) = an exact BCC
%   lattice -- the specific degenerate structure observed. Extra =
%   Wyckoff 6c (the remaining 6 atoms/cell).
%
%   For SG 136 (sigma): core = Wyckoff 2a (2 atoms/cell). There is no
%   simple named structure that 2a alone reduces to here (unlike A15); it
%   is used only as a natural highest-symmetry split point, for the same
%   strategy. Extra = the remaining 28 atoms/cell (4f + 8i + 8i' + 8j).
%
%   For SG 194 (HCP): a single 2-atom Wyckoff orbit (2c) with no internal
%   free parameters -- there is no smaller sub-orbit to split off as a
%   "core" (FindHCPFromWyckoff.m's own bnorm>1e-6 check already guards
%   against the observed failure mode there, collapse to a DIFFERENT SG's
%   trivial solution, not a within-orbit degenerate sub-case). Core = []
%   (empty), extra = the whole orbit, so TRACESPHEREBRANCHARCLENGTH.m's
%   survival check tracks "has the HCP-specific structure factor
%   component decayed toward zero" using the full structure, the only
%   meaningful direction available.
%
%   [RCORE, REXTRA, corelabel] = WYCKOFFCOORDINATESSPLIT(SG) returns
%   fractional coordinates with [RCORE; REXTRA] == WYCKOFFCOORDINATES(SG)
%   (relies on WYCKOFFCOORDINATES.m listing the 2a site first -- true for
%   both SG 223 and SG 136 as currently written).
%
%   See also WYCKOFFCOORDINATES, REDUCEDSEEDFROMSITES.

Rfull = WyckoffCoordinates(SG);

switch SG
    case 223
        Rcore     = Rfull(1:2, :);   % Wyckoff 2a
        Rextra    = Rfull(3:end, :); % Wyckoff 6c
        corelabel = '2a (exact BCC sublattice)';

    case 136
        Rcore     = Rfull(1:2, :);   % Wyckoff 2a
        Rextra    = Rfull(3:end, :); % 4f + 8i + 8i' + 8j
        corelabel = '2a';

    case 194
        Rcore     = zeros(0, 3);     % no sub-orbit to split off -- see header note
        Rextra    = Rfull;           % whole 2c orbit
        corelabel = 'n/a (single orbit, no core/extra split)';

    otherwise
        error('WyckoffCoordinatesSplit: no core/extra split defined for SG %d.', SG);
end

end

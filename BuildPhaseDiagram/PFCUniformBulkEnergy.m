function g = PFCUniformBulkEnergy(alpha, m)
%PFCUNIFORMBULKENERGY  The uniform-state bulk energy g_alpha(m) that
%   DETERMINEE.M subtracts from every space group's energy when
%   parameters.problem.fixedmean is true (its "normalize so that E(m)=0"
%   step, lines ~37-41 there):
%
%     g_alpha(m) = Enonquadratic(m) + linear(0,par)*m^2/2
%                = m^4/4 + (1-alpha)*m^2/2
%
%   using this project's actual Enonlinearity (@(y,par) y.^4/4, see
%   PFCPROBLEMPARAMETERS.M) and linear symbol at zero wavenumber
%   (PFCSYMBOL(0,par) = -2*0+0^2+1-alpha = 1-alpha).
%
%   WHY THIS MATTERS: every MBranch(i).E / determineE output is already
%   E_stored(SG,alpha,m) = E_true(SG,alpha,m) - g_alpha(m), the SAME
%   g_alpha(m) subtracted from every SG at a given (alpha,m) (it depends
%   only on alpha/m, not on SG), which is exactly why comparing two SGs
%   AT THE SAME m (every equi-energy/crossing curve built so far) is
%   unaffected -- g_alpha(m) cancels identically in Ea(m)-Eb(m) there.
%
%   But g_alpha(m) is quartic in m, not affine, so it is NOT a convexity-
%   or tangent-line-preserving shift. A convex-hull / common-tangent
%   (Maxwell) construction -- which is about SLOPES and comparisons
%   across DIFFERENT m -- must be done on E_true = E_stored + g_alpha(m),
%   not on the stored values directly, or the resulting tangent points
%   would be wrong. The uniform state's own candidate curve for that
%   hull is accordingly g_alpha(m) itself (a genuine, generally nonconvex
%   quartic), not the flat E=0 line its STORED energy would suggest.
%
%   See also DETERMINEE, FINDCOEXISTENCEBRIDGES.

g = m.^4/4 + (1 - alpha) .* m.^2/2;

end

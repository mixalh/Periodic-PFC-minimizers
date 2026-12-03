function [m, alpha, gamma] = LBTargetForSG(SG)
%LBTARGETFORSG  (m,alpha) search target for SG 223 (A15) or SG 136
%   (sigma), from LB_to_PFC_A15_sigma_notes.tex's tau=0 line, positive-
%   mass branch (Sec.2): m=gamma/sqrt(6), alpha=gamma^2/2 -- the same map
%   SEED_FK_PFC.m uses to build its crystallographic seed. Single source
%   of truth for both, so the FindUnusualSpheres* scripts and the seed
%   builder can't drift apart.
%
%   See also SEED_FK_PFC, LB_to_PFC_A15_sigma_notes.tex.

switch SG
    case 223
        gamma = 1.35;   % A15
    case 136
        gamma = 0.95;   % sigma
    otherwise
        error('LBTargetForSG:unknownSG', ...
            'No LB target defined for SG %d (only 223=A15, 136=sigma).', SG);
end

m = gamma/sqrt(6);
alpha = gamma^2/2;

end

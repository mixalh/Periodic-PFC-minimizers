% FillSigmaSweepGap.m
%
% Re-sweep SG 136 (sigma) in m at the eleven alpha checkpoints between
% 0.6697 and 0.6987, where its m-sweep from the AlphaStart.mat checkpoint
% misses the branch near m = 0.53 (a double fold in m). The seeds come from
% a Newton chain in alpha that starts at the sigma solution near m = 0.53 of
% the sweep at alpha = 0.66612640, one checkpoint below the gap; each seed
% replaces the sigma sweep in its MBranch_alpha_*.mat file
% (REPAIRMBRANCHFROMSEEDS, Mode 'replace').
%
% Run after BUILDMBRANCHESBYALPHA_PSAC, from BuildPhaseDiagram/.
%
% INPUT   MBranch_alpha_0.66612640.mat and the eleven files of the gap
% OUTPUT  the same files, SG 136 entry replaced
%
% See also REPAIRMBRANCHFROMSEEDS, BUILDMBRANCHESBYALPHA_PSAC, REPRODUCEPAPER.

SourceAlpha = 0.66612640;
SourceM     = 0.53;
GapAlpha    = [0.66974546 0.67336480 0.67698443 0.68060433 0.68181103 0.68301776 ...
               0.68422452 0.68784498 0.69146571 0.69508671 0.69870798];

G  = load(sprintf('MBranch_alpha_%.8f.mat', SourceAlpha));
br = G.MBranch([G.MBranch.SG] == 136).branch;
near = find(abs([br.m] - SourceM) < 3e-3);
if isempty(near)
    error('FillSigmaSweepGap:noDonor', 'No SG 136 point near m = %.2f at alpha = %.8f.', SourceM, SourceAlpha);
end
[~, ii] = min([br(near).E]);
x   = br(near(ii)).x;
par = br(near(ii)).parameters;
fprintf('donor point m = %.4f, E = %.4e, kappa_1 = %.4f\n', br(near(ii)).m, br(near(ii)).E, x.kappa(1));
par.problem.mean = SourceM;
[x, par] = computezero(x, par);

GapSeeds = struct('alpha', {}, 'x', {}, 'parameters', {}, 'SG', {}, 'SourceAlpha', {});
for a = GapAlpha
    par.problem.alpha = a;
    for r = 1:3
        [x, par] = computezero(x, par);
        if norm(determineF(x, par)) < 1e-10, break; end
    end
    if norm(determineF(x, par)) >= 1e-10
        error('FillSigmaSweepGap:seed', 'Seed did not converge at alpha = %.8f.', a);
    end
    GapSeeds(end+1) = struct('alpha', a, 'x', x, 'parameters', par, 'SG', 136, 'SourceAlpha', SourceAlpha); %#ok<SAGROW>
end
fprintf('%d gap seeds\n', numel(GapSeeds));

Rep = RepairMBranchFromSeeds([], GapSeeds, struct('Mode', 'replace'));
disp(struct2table(rmfield(Rep(:), 'file')));

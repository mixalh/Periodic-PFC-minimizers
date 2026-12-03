function [keep, info] = PositiveFoldMask(m, E, istart)
%POSITIVEFOLDMASK  Keep only the part of an m-sweep between the start and
%   the first fold, in each direction, at which the energy is already
%   above the uniform state (E > 0; DETERMINEE.M normalizes uniform to 0).
%
%   WHY: a phase's branch crosses the uniform state (E = 0) and then ends
%   at a fold. Everything ContMPA follows beyond that fold is not the pure
%   phase: first its unstable partner (higher E, harmless), then a family
%   of sheets with progressively larger cells whose energy near the
%   uniform boundary DROPS BELOW the pure phase. At alpha = 0.702 the
%   first of these (SG136, two folds past the m = 0.603 fold, kappa only
%   ~13% off) undercut the sigma branch by 5e-4 and produced a spurious
%   sigma sliver along the uniform boundary; KAPPACONTINUITYMASK alone
%   does not catch it because its kappa is still close to the start.
%
%   A fold with E < 0 (e.g. SG136's S-shaped double fold at m ~ 0.39-0.43
%   near alpha ~ 0.68) is NOT a cut point: that is hysteresis within the
%   ordered phase.
%
%   INPUT  m, E   1 x N path in continuation order; ISTART index of the
%                 sweep's starting solution.
%   OUTPUT keep   1 x N logical; info.cut = [backward forward] cut indices
%                 (NaN where none).

m = m(:)'; E = E(:)';
N = numel(m);
keep = true(1, N);
info = struct('cut', [NaN NaN]);
if N < 3
    return;
end
d = diff(m);
tp = 1 + find(d(1:end-1).*d(2:end) < 0);   % turning-point indices
fwd = tp(tp > istart & E(tp) > 0);
if ~isempty(fwd)
    keep(fwd(1)+1:end) = false;
    info.cut(2) = fwd(1);
end
bwd = tp(tp < istart & E(tp) > 0);
if ~isempty(bwd)
    keep(1:bwd(end)-1) = false;
    info.cut(1) = bwd(end);
end
end

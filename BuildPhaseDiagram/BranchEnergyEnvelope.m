function E = BranchEnergyEnvelope(m, EE, keep, mvec)
%BRANCHENERGYENVELOPE  Lowest energy over all segments of one m-sweep,
%   interpolated onto the fixed grid MVEC -- the MBranch(j).E envelope.
%
%   The path (m, EE), in continuation order, is split at turning points in
%   m, at steps larger than 10x the mean |dm|, and wherever KEEP changes
%   (so a rejected stretch never gets interpolated across). Each segment's
%   KEPT points are linearly interpolated onto the part of MVEC they span;
%   E is the pointwise minimum over segments. Grid points no segment
%   reaches stay NaN (NOT 0 -- see EXTENDINM.M).
%
%   Shared by EXTENDINM.M and APPLYKAPPAMASKTOMBRANCHFILES.M so the
%   live sweep and the post-processor of saved files build E identically.
%
%   INPUT  m, EE  1 x N path; KEEP 1 x N logical (default all true);
%          MVEC   grid. OUTPUT E  numel(MVEC) x 1.

m = m(:)'; EE = EE(:)';
N = numel(m);
if nargin < 3 || isempty(keep)
    keep = true(1, N);
end
keep = logical(keep(:)');

mEE = min(EE(keep));
if isempty(mEE)
    mEE = 0;
end
dm = diff(m);

inds = 1+find(dm(1:end-1).*dm(2:end) < 0);
inds = [inds(:); find(abs(dm) > 10*mean(abs(dm)))'];
inds = [inds; find(diff(keep(:)) ~= 0) + 1];   % rejected stretches break segments
inds = sort(unique(inds));
inds(inds == 1 | inds == N) = [];

if ~isempty(inds)
    E = NaN + zeros(length(mvec), length(inds)+1);
    linds = [1; inds];
    rinds = [inds; N];
else
    E = NaN + zeros(length(mvec), 1);
    linds = 1;
    rinds = N;
end

if N > 0
    for i = 1:length(rinds)
        seg = linds(i):rinds(i);
        seg = seg(keep(seg));
        if numel(seg) < 2
            continue;   % segment entirely (or all but one point) rejected
        end
        mt = m(seg);
        Et = EE(seg);
        active = find(mvec >= min(mt) & mvec <= max(mt));
        if length(active) >= 2
            E(active, i) = interp1(mt, Et, mvec(active), 'linear');
        end
    end
end
E = min(E, [], 2);
E(E <= 1.1*mEE) = NaN;  % discard implausible interpolation outliers (below the branch's own global min)

end

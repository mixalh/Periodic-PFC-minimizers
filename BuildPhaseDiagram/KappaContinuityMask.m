function [keep, dev, info] = KappaContinuityMask(m, kappa, istart, tol)
%KAPPACONTINUITYMASK  Flag points of one m-sweep that are NOT the same
%   structure as the sweep's starting solution, judged by the domain
%   parameter kappa.
%
%   WHY: ContMPA follows a branch through folds in m. Past the fold that
%   ends a phase's existence (beyond its crossing with the uniform state),
%   the walk can drift onto sheets whose cell is several times larger
%   (kappa falling toward 0) and whose energy is LOWER than the pure phase
%   at the same m -- most plausibly phase-separated states (pure phase +
%   uniform in one big cell), whose energy keeps dropping as kappa -> 0.
%   EXTENDINM.M's min-over-segments envelope then credited those energies
%   to the pure phase. Seen directly at alpha=0.601: SG136 segments with
%   kappa 0.43-1.72 (log-ratio) away from the start supplied 52 envelope
%   grid points, SG230 143 of them.
%
%   A fixed "kappa within X% of its starting value" rule does not work:
%   on the start segment itself kappa legitimately drifts smoothly by up
%   to ~40% (SG -12/221/229 at alpha=0.6). So the reference is the START
%   SEGMENT's own kappa at the SAME m: split the path at turning points in
%   m, take the segment containing ISTART as the reference curve
%   kappa_ref(m) (held constant at its end values outside its m-range),
%   and reject every point on any OTHER segment whose kappa differs from
%   kappa_ref(m) by more than TOL in max-component |log| ratio. Points on
%   the start segment are always kept. A same-structure partner sheet
%   (e.g. SG136's genuine double fold near alpha~0.68) sits at nearly the
%   same kappa as the reference at the same m and is kept.
%
%   INPUT   m       1 x N path parameter values (in path order)
%           kappa   J x N kappa values (columns in path order)
%           istart  index of the sweep's starting solution in the path
%           tol     max allowed |log(kappa/kappa_ref(m))| (default 0.2)
%   OUTPUT  keep    1 x N logical
%           dev     1 x N deviation used for the decision (0 on the start
%                   segment)
%           info    struct: seg_left, seg_right, start_seg

if nargin < 4 || isempty(tol)
    tol = 0.2;
end
m = m(:)';
N = numel(m);
kappa = abs(reshape(kappa, [], N));
keep = true(1, N);
dev = zeros(1, N);
info = struct('seg_left', 1, 'seg_right', N, 'start_seg', 1);
if N < 3
    return;
end

% Segments between genuine turning points in m. Unlike EXTENDINM.M's
% envelope split, a large step in m (> 10x mean |dm|, e.g. at the junction
% of ContMPA's backward and forward walks, where step sizes differ) is
% NOT by itself a new segment -- that produced a 4-point "start segment"
% for SG -11 at alpha=0.898 and wrongly rejected its whole continuing
% sheet. A large m-step only splits when kappa ALSO jumps by more than TOL
% across it (a real discontinuity, e.g. a branch switch).
d = diff(m);
inds = 1 + find(d(1:end-1).*d(2:end) < 0);
jumps = find(abs(d) > 10*mean(abs(d)));
if ~isempty(jumps)
    kjump = max(abs(log(kappa(:, jumps+1) ./ kappa(:, jumps))), [], 1);
    inds = [inds(:); jumps(kjump > tol)' + 1];
end
inds = sort(unique(inds(:)));
inds(inds == 1 | inds == N) = [];
L = [1; inds];
R = [inds; N];
s0 = find(L <= istart & istart <= R, 1);
info.seg_left = L; info.seg_right = R; info.start_seg = s0;

% Reference kappa(m) from the start segment.
sref = L(s0):R(s0);
[mref, iu] = unique(m(sref));
kref = kappa(:, sref(iu));
if numel(mref) < 2
    return;   % degenerate start segment: nothing to compare against
end

others = setdiff(1:N, sref);
mo = min(max(m(others), mref(1)), mref(end));   % clamp outside the ref range
kr = interp1(mref, kref', mo, 'linear')';
if size(kr, 1) ~= size(kappa, 1)
    kr = kr';
end
dev(others) = max(abs(log(kappa(:, others) ./ kr)), [], 1);
keep(others) = dev(others) <= tol;

end

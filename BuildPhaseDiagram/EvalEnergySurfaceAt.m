function E = EvalEnergySurfaceAt(Surface, SG, alpha_q, m_q)
%EVALENERGYSURFACEAT  Interpolates SG's own energy at (ALPHA_Q, M_Q) from
%   the lightweight per-alpha slices built by BUILDENERGYSURFACE.M --
%   linear in m within the one or two alpha slices bracketing ALPHA_Q,
%   then linear in alpha between them. Returns NaN wherever SG isn't
%   present (not yet nucleated at that alpha, or M_Q is past however far
%   its branch was computed there), rather than extrapolating a guess --
%   callers (see ISCURVEPOINTGLOBALLYMINIMAL.M) treat NaN as "this SG
%   doesn't compete here", which is correct: a phase that was never
%   solved there can't be credited with beating anything.
%
%   SG == -99 (the uniform state) is a special case: DETERMINEE.M's own
%   normalization makes its energy identically 0 for any alpha/m, so no
%   surface lookup is needed at all.
%
%   See also BUILDENERGYSURFACE, ISCURVEPOINTGLOBALLYMINIMAL.

if SG == -99
    E = 0;
    return;
end

E = NaN;

alphas = [Surface.alpha];
present = false(1, numel(Surface));
for k = 1:numel(Surface)
    present(k) = any(Surface(k).SG == SG);
end
idx = find(present);
if isempty(idx)
    return;
end

[a_sorted, order] = sort(alphas(idx));
idx_sorted = idx(order);

if alpha_q <= a_sorted(1)
    k_lo = idx_sorted(1); k_hi = k_lo; w = 0;
elseif alpha_q >= a_sorted(end)
    k_lo = idx_sorted(end); k_hi = k_lo; w = 0;
else
    j = find(a_sorted <= alpha_q, 1, 'last');
    k_lo = idx_sorted(j);
    k_hi = idx_sorted(j+1);
    denom = a_sorted(j+1) - a_sorted(j);
    if denom > 0
        w = (alpha_q - a_sorted(j)) / denom;
    else
        w = 0;
    end
end

E_lo = local_eval_one_alpha(Surface(k_lo), SG, m_q);
if k_hi == k_lo
    E = E_lo;
    return;
end
E_hi = local_eval_one_alpha(Surface(k_hi), SG, m_q);
if isnan(E_lo) || isnan(E_hi)
    % SG doesn't cover m_q on both bracketing sides -- don't extrapolate
    % across a gap in its own coverage.
    E = NaN;
else
    E = (1 - w) * E_lo + w * E_hi;
end

end

%% ========================================================================
function E = local_eval_one_alpha(S, SG, m_q)
row = find(S.SG == SG, 1);
if isempty(row)
    E = NaN;
    return;
end
m = S.m;
Evec = S.E(row, :);
valid = ~isnan(Evec);
if nnz(valid) < 2
    E = NaN;
    return;
end
m_valid = m(valid);
if m_q < min(m_valid) || m_q > max(m_valid)
    E = NaN;
    return;
end
E = interp1(m_valid, Evec(valid), m_q, 'linear');
end
